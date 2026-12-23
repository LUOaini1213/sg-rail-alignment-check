"""Results files agree with each other and with an independent re-computation."""
import math

import numpy as np
import pytest

from conftest import load_csv, load_json
from railalign import config as C
from railalign import design, fit, osm

CRIT = design.load_criteria()


def majors():
    return [r for r in load_csv("results/curves.csv") if r["class"] == "major"]


def test_segment_matches_the_snapshot():
    seg = load_json("results/segment.json")
    tr = osm.tracks()["eastbound"]
    assert seg["vertices"] == len(tr.x)
    assert seg["length_m"] == pytest.approx(tr.s[-1], abs=1e-3)
    assert seg["way_ids"] == tr.way_ids
    assert seg["osm_sha256"] == load_json(C.RAW_OSM_META)["sha256"]
    refs = [s["ref"] for s in seg["stations"]]
    assert refs == ["EW33", "EW32", "EW31", "EW30", "EW29", "EW28"]
    ch = [s["chainage_m"] for s in seg["stations"]]
    assert ch == sorted(ch)
    # README says "viaduct throughout": every way of the track carries the same bridge tag
    assert seg["track_ways_without_bridge_tag"] == 0 and len(seg["osm_tags_on_track_ways"]["bridge"]) == 1


def test_element_counts_and_curve_radii_agree():
    els = load_csv("results/elements.csv")
    summ = load_json("results/fit_summary.json")
    for kind in ("line", "spiral", "arc"):
        assert summ["elements_by_type"][kind] == sum(1 for e in els if e["type"] == kind)
    assert summ["elements"] == len(els)
    curves = load_csv("results/curves.csv")
    assert summ["curves"] == len(curves)
    assert summ["major_curves"] == len(majors())
    arcs = {e["element"].split(".")[0]: e for e in els if e["type"] == "arc"}
    for c in curves:
        assert float(arcs[c["curve"]]["radius_m"]) == pytest.approx(float(c["radius_m"]), abs=1e-3)
        assert (arcs[c["curve"]]["turn"]) == c["turn"]
    total = sum(float(e["length_m"]) for e in els)
    assert total == pytest.approx(summ["alignment_length_m"], abs=0.05)      # 3-decimal lengths, summed


def test_minor_curves_use_the_assumed_radius_or_less():
    for c in load_csv("results/curves.csv"):
        if c["class"] == "minor":
            assert c["radius_source"] == "assumed"
            assert float(c["radius_m"]) <= C.R_MINOR_ASSUMED_M + 1e-6
            assert float(c["deflection_deg"]) < C.MAJOR_DEFLECTION_DEG
        else:
            assert float(c["deflection_deg"]) >= C.MAJOR_DEFLECTION_DEG - 1.0


def test_chosen_clothoid_is_the_profile_minimum_and_inside_its_interval():
    prof = load_csv("results/transition_profiles.csv")
    thr = load_json("results/fit_summary.json")["profile_chi2_threshold_m2"]
    offs = np.array([float(r["offset_m"]) for r in load_csv("results/vertex_offsets.csv")])
    # threshold = chi-square(1 dof, 95 %) x residual variance (vertices minus fitted parameters)
    dof = len(offs) - load_json("results/fit_summary.json")["free_parameters"]
    assert thr == pytest.approx(3.841458820694124 * np.sum(offs ** 2) / dof, abs=2e-3)
    for c in majors():
        rows = [r for r in prof if r["curve"] == c["curve"]]
        assert [float(r["ls_m"]) for r in rows] == [float(v) for v in C.LS_GRID_M]
        ok = [r for r in rows if r["feasible"] == "True"] or rows      # accepted local re-fits only
        smin = min(float(r["ssr_vertices_m2"]) for r in ok)
        chosen = [r for r in ok if float(r["ls_m"]) == float(c["clothoid_m"])][0]
        assert float(chosen["ssr_vertices_m2"]) == pytest.approx(smin, abs=1e-4)
        inside = [float(r["ls_m"]) for r in ok if float(r["ssr_vertices_m2"]) <= smin + thr]
        lo, hi = float(c["clothoid_95_low_m"]), float(c["clothoid_95_high_m"])
        assert (lo, hi) == (min(inside), max(inside))
        assert (c["clothoid_95_high_is_grid_end"] == "True") == (hi == max(C.LS_GRID_M))
        radii = [float(r["radius_m"]) for r in ok if float(r["ssr_vertices_m2"]) <= smin + thr]
        assert float(c["radius_over_clothoid_range_min_m"]) == pytest.approx(min(radii), abs=1e-3)
        assert float(c["radius_over_clothoid_range_max_m"]) == pytest.approx(max(radii), abs=1e-3)
        for r in rows:
            assert (r["in_95_interval"] == "True") == (r in ok and float(r["ssr_vertices_m2"]) <= smin + thr)


def test_accepted_refits_overlap_by_at_most_the_tolerance():
    """The overlap penalty is soft: micrometre overlaps must not decide which re-fits count."""
    summ = load_json("results/fit_summary.json")
    tol = summ["settings"]["overlap_tolerance_mm"]
    assert tol == pytest.approx(1000.0 * C.OVERLAP_TOL_M) and tol / 1000.0 <= 0.011 * summ["vertex_offset_rms_m"]
    for r in load_csv("results/transition_profiles.csv"):
        assert (r["feasible"] == "True") == (float(r["overlap_mm"]) < tol), r
    mc = load_csv("results/monte_carlo.csv")
    assert all(float(r["overlap_mm"]) < tol for r in mc if r["converged"] == "True")
    ok = {r["seed"] for r in mc if r["converged"] == "True"}
    assert summ["monte_carlo_converged"] == len(ok)
    assert summ["monte_carlo_sigma_m"] == pytest.approx(summ["sigma0_m"], abs=1e-4)


def test_well_determined_curves_hold_in_every_refit_variant():
    """A curve is called well determined only if no clothoid length, processing choice or the
    other track moves its radius by more than 10 %."""
    s = load_json("results/summary.json")
    sens = [r for r in load_csv("results/sensitivity.csv") if "no fit" not in r["variant"]]
    good = []
    for c in majors():
        R = float(c["radius_m"])
        rows = [r for r in sens if r["curve"] == c["curve"]]
        span = float(c["radius_over_clothoid_range_max_m"]) - float(c["radius_over_clothoid_range_min_m"])
        if span <= 0.1 * R and all(r["matched"] == "True" and abs(float(r["radius_m"]) - R) <= 0.1 * R for r in rows):
            good.append(c["curve"])
    assert s["well_determined_curves"] == ", ".join(good)
    assert s["sensitivity_fit_choices_max_abs_dr_well_m"] <= 0.1 * s["well_determined_radius_max_m"]


def test_monte_carlo_percentiles_recomputed():
    mc = load_csv("results/monte_carlo.csv")
    for c in majors():
        arr = np.array([float(r["radius_m"]) for r in mc if r["curve"] == c["curve"]])
        assert len(arr) == load_json("results/fit_summary.json")["monte_carlo_runs"]
        assert float(c["radius_mc_p2_5_m"]) == pytest.approx(np.percentile(arr, C.MC_PERCENTILES[0]), abs=1e-3)
        assert float(c["radius_mc_p97_5_m"]) == pytest.approx(np.percentile(arr, C.MC_PERCENTILES[1]), abs=1e-3)
        assert float(c["radius_mc_sd_m"]) == pytest.approx(np.std(arr, ddof=1), abs=1e-3)
        assert float(c["radius_mc_p2_5_m"]) < float(c["radius_mc_p97_5_m"])


def test_design_speeds_recomputed_from_the_formula():
    """V = sqrt(R (D + I) / 11.82) with the CDC limits, re-derived here without the module."""
    caps = {("concrete", "desirable"): 125 + 100, ("concrete", "absolute"): 150 + 110,
            ("ballasted", "desirable"): 110 + 100, ("ballasted", "absolute"): 125 + 110}
    rows = load_csv("results/design_check.csv")
    assert len(rows) == 4 * len(majors())
    for r in rows:
        R = float(r["radius_m"])
        v = math.sqrt(R * caps[(r["track_form"], r["limits"])] / 11.82)
        assert float(r["speed_radius_kmh"]) == pytest.approx(v, abs=1e-3)
        exp = "ok" if R >= 500 else ("below minimum" if R >= 400 else "below absolute minimum")
        assert r["radius_check"] == exp
        assert float(r["operating_speed_estimate_kmh"]) == pytest.approx(v - 10, abs=1e-3)


def test_cant_table_recomputed():
    for r in load_csv("results/cant_table.csv"):
        R, V = float(r["radius_m"]), float(r["speed_kmh"])
        deq = math.floor(11.82 * V * V / R + 0.5)
        assert int(r["equilibrium_cant_mm"]) == deq
        D = int(r["applied_cant_assumed_mm"])
        assert D == 125
        assert int(r["cant_deficiency_mm"]) == max(deq - D, 0)
        assert int(r["cant_excess_mm"]) == max(D - deq, 0)
        assert float(r["lateral_acceleration_ms2"]) == pytest.approx(max(deq - D, 0) * 9.81 / 1500, abs=1e-4)
        assert (r["deficiency_within_maximum"] == "True") == (deq - D <= 100)


def test_platform_check_recomputed_from_elements():
    els = load_csv("results/elements.csv")
    for p in load_csv("results/platform_check.csv"):
        a, b = float(p["platform_start_m"]) - 20, float(p["platform_end_m"]) + 20
        curved = [e["element"] for e in els if e["type"] != "line"
                  and float(e["chainage_end_m"]) > a and float(e["chainage_start_m"]) < b]
        assert (p["straight_with_clearance"] == "True") == (not curved)
        assert p["curved_elements_within_clearance"].split() == curved


def test_residual_statistics_recomputed():
    offs = np.array([float(r["offset_m"]) for r in load_csv("results/vertex_offsets.csv")])
    summ = load_json("results/fit_summary.json")
    assert summ["vertex_offset_rms_m"] == pytest.approx(np.sqrt(np.mean(offs ** 2)), abs=1e-3)
    assert summ["vertex_offset_max_m"] == pytest.approx(np.max(np.abs(offs)), abs=1e-3)
    assert len(offs) == load_json("results/segment.json")["vertices"]


@pytest.mark.slow
def test_refit_with_committed_clothoids_reproduces_the_radii():
    """Re-run the baseline fit (clothoid lengths held at the committed values): the radii in
    results/curves.csv are reproduced from the raw OSM snapshot."""
    tr = osm.tracks()["eastbound"]
    curves = load_csv("results/curves.csv")
    fixed = {i: float(c["clothoid_m"]) for i, c in enumerate(curves)}
    regs, res, _ = fit.reconstruct(tr.x, tr.y, spirals_fixed=fixed, dense_cov=False)
    assert len(regs) == len(curves)
    for c, r in zip(res.curves, curves):
        # 0.5 m, or a tenth of the Monte Carlo range for the flat (poorly determined) curves
        tol = 0.5
        if r["class"] == "major":
            tol = max(tol, 0.1 * (float(r["radius_mc_p97_5_m"]) - float(r["radius_mc_p2_5_m"])))
        assert c.radius == pytest.approx(float(r["radius_m"]), abs=tol)
    _, off = res.alignment.project(tr.x, tr.y)
    rms = load_json("results/fit_summary.json")["vertex_offset_rms_m"]
    assert float(np.sqrt(np.mean(off ** 2))) == pytest.approx(rms, abs=2e-3)


def test_summary_is_recomputed_from_the_tables():
    """results/summary.json (the README headline numbers) equals a fresh build from the tables."""
    from railalign import pipeline, summary
    fresh = pipeline._clean(summary.build())
    stored = load_json("results/summary.json")
    assert set(fresh) == set(stored)
    for k, v in fresh.items():
        if isinstance(v, float):
            assert stored[k] == pytest.approx(v, abs=1e-6), k
        else:
            assert stored[k] == v, k
    assert load_json("results/criteria_used.json") == pipeline._clean(summary.criteria_used())
