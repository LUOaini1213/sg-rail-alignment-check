"""Headline numbers for the README, derived from the results tables -> results/summary.json."""
import csv
import json

import numpy as np

from . import config as C


def _csv(rel):
    with open(C.ROOT / rel, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def _json(rel):
    return json.loads((C.ROOT / rel).read_text(encoding="utf-8"))


NEAR_STATION_M = 300.0


def _f(rows, key):
    return np.array([float(r[key]) for r in rows if r[key] not in ("", None)])


def build():
    curves = _csv("results/curves.csv")
    major = [r for r in curves if r["class"] == "major"]
    minor = [r for r in curves if r["class"] == "minor"]
    sens = _csv("results/sensitivity.csv")
    des = _csv("results/design_check.csv")
    plat = _csv("results/platform_check.csv")
    exp = _json("results/exports.json")
    fs = _json("results/fit_summary.json")
    seg = _json("results/segment.json")
    R = _f(major, "radius_m")
    half = (_f(major, "radius_mc_p97_5_m") - _f(major, "radius_mc_p2_5_m")) / 2.0
    lo, hi = _f(major, "clothoid_95_low_m"), _f(major, "clothoid_95_high_m")
    span = _f(major, "radius_over_clothoid_range_max_m") - _f(major, "radius_over_clothoid_range_min_m")
    # re-fit variants: change of each radius when one processing choice (or the track) is changed; no match = inf
    refit = {r["curve"]: [float(s["delta_radius_m"]) if s["matched"] == "True" else np.inf for s in sens
                          if s["curve"] == r["curve"] and not s["variant"].startswith("curvature plateau")] for r in major}
    moves = [max([sp] + [abs(d) for d in refit[r["curve"]]]) for r, sp in zip(major, span)]
    poor = [r["curve"] for r, mv, rr in zip(major, moves, R) if mv > C.POORLY_DETERMINED_REL * rr]
    good = [r["curve"] for r, mv, rr in zip(major, moves, R) if mv <= C.POORLY_DETERMINED_REL * rr]
    Rg = np.array([float(r["radius_m"]) for r in major if r["curve"] in good])
    from .design import load_criteria
    rlim = load_criteria()["radius_min_m"]["mainline_aboveground"]
    # largest radius each curve could have: Monte Carlo upper percentile, any plausible clothoid length, any re-fit variant
    r_upper = np.maximum(_f(major, "radius_mc_p97_5_m"), _f(major, "radius_over_clothoid_range_max_m"))
    r_upper = np.maximum(r_upper, [rr + max(refit[r["curve"]]) for r, rr in zip(major, R)])
    robust_below = [r["curve"] for r, ru in zip(major, r_upper) if ru < rlim["absolute_minimum"]]

    def sel(form, level):
        return [r for r in des if r["track_form"] == form and r["limits"] == level]

    def dr(pred, which):
        v = [abs(float(r["delta_radius_m"])) for r in sens
             if pred(r["variant"]) and r["matched"] == "True" and r["curve"] in which]
        return max(v) if v else None

    def drange(pred, which=None):
        v = [float(r["delta_radius_m"]) for r in sens
             if pred(r["variant"]) and r["matched"] == "True" and (which is None or r["curve"] in which)]
        return (min(v), max(v)) if v else (None, None)

    def fit_choice(v):
        return not v.startswith("other track") and not v.startswith("curvature plateau")

    other_lo, other_hi = drange(lambda v: v.startswith("other track"), good)
    plateau = {}
    for sg in C.SENS_SIGMAS_M:
        a, b = drange(lambda v, sg=sg: v == "curvature plateau, sigma %g m (no fit)" % sg)
        plateau["sigma_%g" % sg] = {"min_m": a, "max_m": b}
    from .osm import transformer
    tf = transformer()
    proj_ops = [op.name for op in tf.operations if op.accuracy >= 0] if tf.operations else []
    return {
        "mc_percentile_low": C.MC_PERCENTILES[0], "mc_percentile_high": C.MC_PERCENTILES[1],
        "profile_confidence_pct": 100.0 * C.PROFILE_CONFIDENCE, "profile_dof": 1,
        "residual_percentile": C.RESIDUAL_PERCENTILE,
        "proj_operation": "; ".join(proj_ops) or tf.description,
        "proj_accuracy_m": tf.accuracy,
        "segment_km": seg["length_m"] / 1000.0,
        "stations": len(seg["stations"]),
        "major_curves": len(major), "minor_curves": len(minor),
        "near_station_m": NEAR_STATION_M,
        "minor_curves_near_station": sum(
            1 for r in minor if min(abs(float(r["chainage_ts_m"]) - s["chainage_m"]) for s in seg["stations"]) <= NEAR_STATION_M),
        "major_radius_min_m": float(R.min()), "major_radius_max_m": float(R.max()),
        "major_deflection_min_deg": float(_f(major, "deflection_deg").min()),
        "major_deflection_max_deg": float(_f(major, "deflection_deg").max()),
        "minor_deflection_min_deg": float(_f(minor, "deflection_deg").min()) if minor else None,
        "minor_deflection_max_deg": float(_f(minor, "deflection_deg").max()) if minor else None,
        "radius_mc_halfwidth_max_m": float(half.max()), "radius_mc_halfwidth_min_m": float(half.min()),
        "poorly_determined_rel_pct": 100.0 * C.POORLY_DETERMINED_REL,
        "poorly_determined_curves": ", ".join(poor) if poor else "none", "poorly_determined_count": len(poor),
        "well_determined_curves": ", ".join(good), "well_determined_count": len(good),
        "well_determined_radius_min_m": float(Rg.min()) if len(Rg) else None,
        "well_determined_radius_max_m": float(Rg.max()) if len(Rg) else None,
        "radius_span_over_clothoids_max_m": float(span.max()),
        "radius_jacobian_se_max_m": float(_f(major, "radius_se_jacobian_m").max()),
        "majors_below_absolute_minimum": int(np.sum(R < rlim["absolute_minimum"])),
        "majors_below_minimum": int(np.sum(R < rlim["minimum"])),
        "majors_robustly_below_absolute_minimum": len(robust_below),
        "majors_robustly_below_absolute_minimum_names": ", ".join(robust_below) or "none",
        "clothoid_best_min_m": float(_f(major, "clothoid_m").min()), "clothoid_best_max_m": float(_f(major, "clothoid_m").max()),
        "clothoid_95_low_max_m": float(lo.max()), "clothoid_95_high_min_m": float(hi.min()), "clothoid_95_high_max_m": float(hi.max()),
        "majors_where_no_clothoid_not_rejected": int(np.sum(lo <= 0.0)),
        "majors_where_longest_clothoid_not_rejected": sum(1 for r in major if r["clothoid_95_high_is_grid_end"] == "True"),
        "clothoid_grid_max_m": float(max(C.LS_GRID_M)), "clothoid_95_low_min_m": float(lo.min()),
        "clothoid_grid_step_m": float(C.LS_GRID_M[1] - C.LS_GRID_M[0]),
        "sensitivity_fit_choices_max_abs_dr_well_m": dr(fit_choice, good),
        "sensitivity_fit_choices_max_abs_dr_poor_m": dr(fit_choice, poor),
        "sensitivity_other_track_dr_min_m": other_lo, "sensitivity_other_track_dr_max_m": other_hi,
        "plateau": plateau,
        "speed_radius_desirable_min_kmh": float(_f(sel("concrete", "desirable"), "speed_radius_kmh").min()),
        "speed_radius_desirable_max_kmh": float(_f(sel("concrete", "desirable"), "speed_radius_kmh").max()),
        "speed_radius_desirable_well_min_kmh": min((float(r["speed_radius_kmh"]) for r in sel("concrete", "desirable") if r["curve"] in good), default=None),
        "speed_radius_desirable_well_max_kmh": max((float(r["speed_radius_kmh"]) for r in sel("concrete", "desirable") if r["curve"] in good), default=None),
        "speed_radius_absolute_min_kmh": float(_f(sel("concrete", "absolute"), "speed_radius_kmh").min()),
        "speed_radius_absolute_max_kmh": float(_f(sel("concrete", "absolute"), "speed_radius_kmh").max()),
        "speed_radius_ballasted_desirable_min_kmh": float(_f(sel("ballasted", "desirable"), "speed_radius_kmh").min()),
        "speed_radius_ballasted_desirable_max_kmh": float(_f(sel("ballasted", "desirable"), "speed_radius_kmh").max()),
        "transition_needed_desirable_min_m": float(_f(sel("concrete", "desirable"), "transition_needed_m").min()),
        "transition_needed_desirable_max_m": float(_f(sel("concrete", "desirable"), "transition_needed_m").max()),
        "speed_with_95_high_clothoid_desirable_min_kmh": float(_f(sel("concrete", "desirable"), "speed_with_95_high_clothoid_kmh").min()),
        "speed_with_95_high_clothoid_desirable_max_kmh": float(_f(sel("concrete", "desirable"), "speed_with_95_high_clothoid_kmh").max()),
        "platforms_checked": len(plat),
        "platforms_straight_with_clearance": sum(1 for p in plat if p["straight_with_clearance"] == "True"),
        "landxml_valid": exp["landxml"]["valid"], "landxml_errors": len(exp["landxml"]["errors"]),
        "landxml_elements": exp["landxml"]["elements"],
        "landxml_readback_max_mm": exp["landxml"]["readback_max_position_difference_mm"],
        "dxf_entities": exp["dxf"]["lines"] + exp["dxf"]["arcs"] + exp["dxf"]["spiral_polylines"],
        "dgn_features": exp.get("dgn", {}).get("features"),
        "setout_rows": exp["setout"]["rows"],
        "vertex_offset_rms_m": fs["vertex_offset_rms_m"],
    }


def criteria_used():
    """The transcribed LTA values the code used, copied so the README can quote them from results/."""
    from .design import load_criteria
    crit = load_criteria()
    keep = ["document", "url", "retrieved", "pdf_sha256", "copyright", "track_gauge_mm", "radius_min_m", "platform_track_straight_clearance_m",
            "element_length", "equilibrium_cant", "applied_cant_max_mm", "cant_deficiency_plain_line_mm",
            "lateral_acceleration_formula", "operating_below_permissible_kmh", "transition_required_if_deficiency_mm",
            "cant_gradient", "rate_of_change_of_cant_mm_s",
            "rate_of_change_of_cant_deficiency_mm_s", "transition_length_m"]
    return {k: crit[k] for k in keep}


def write():
    out = build()
    from .pipeline import write_json
    write_json("results/summary.json", out)
    write_json("results/criteria_used.json", criteria_used())
    return out
