"""Tests added after mutation round 1 (each targets a mutant that survived round 1)."""
import math

import pytest

from railalign import design as D
from railalign import exports, fit, pipeline
from railalign import geometry as G

CRIT = D.load_criteria()


def test_limit_sets_are_the_cdc_values():
    want = {("concrete", "desirable"): (125, 100, 35, 35, 8.0), ("concrete", "absolute"): (150, 110, 50, 55, 5.0),
            ("ballasted", "desirable"): (110, 100, 35, 35, 8.0), ("ballasted", "absolute"): (125, 110, 50, 55, 5.0)}
    for (form, level), (dmax, imax, rd, ri, gk) in want.items():
        lim = D.limits(CRIT, form, level)
        assert (lim.d_max, lim.i_max, lim.rate_d, lim.rate_i, lim.grad_k) == (dmax, imax, rd, ri, gk)
        assert lim.grad_abs == 500.0 and lim.lt_abs_min == 20


def test_deficiency_term_uses_its_own_rate_limit():
    lim_a = D.limits(CRIT, "concrete", "absolute")
    # I governs: 80 * 120 / (55 * 3.6) = 48.48 m (with the 50 mm/s cant rate it would be 53.3 m)
    assert D.transition_length_required(80, 40, 120, lim_a) == pytest.approx(80 * 120 / (55 * 3.6))


def test_one_short_transition_makes_the_curve_untransitioned():
    sp = D.permissible_speed(350, 10, 60, CRIT, "concrete", "desirable")
    assert not sp.transitions_used and sp.applied_cant == 0
    assert sp.speed == pytest.approx(math.sqrt(30 * 350 / 11.82))


def _known():
    pis = [(0.0, 0.0), (600.0, 0.0), (1000.0, 380.0), (1700.0, 300.0)]
    return G.build(pis, [G.Curve(380.0, 50.0, 50.0), G.Curve(520.0, 0.0, 0.0)]).alignment


def test_dxf_writer_round_trip_both_turn_directions(tmp_path):
    al = _known()
    p = tmp_path / "t.dxf"
    exports.write_dxf(al, p)
    d = exports.read_dxf(p)
    arcs = [e for e in al.elements if e.kind == "arc"]
    assert len(d["arcs"]) == len(arcs) == 2
    assert {math.copysign(1, e.k0) for e in arcs} == {1.0, -1.0}
    for e, (c, r, a0, a1) in zip(arcs, d["arcs"]):
        x1, y1, _ = e.end()
        start, end = ((e.x0, e.y0), (x1, y1)) if e.k0 > 0 else ((x1, y1), (e.x0, e.y0))
        assert math.dist(start, (c[0] + r * math.cos(math.radians(a0)), c[1] + r * math.sin(math.radians(a0)))) < 1e-6
        assert math.dist(end, (c[0] + r * math.cos(math.radians(a1)), c[1] + r * math.sin(math.radians(a1)))) < 1e-6
        sweep = (a1 - a0) % 360.0
        assert math.radians(sweep) * r == pytest.approx(e.length, rel=1e-9)


def test_setout_rows_bearings_on_a_known_alignment():
    al = _known()
    rows = exports.setout_rows(al, 20.0)
    assert rows[0]["bearing_deg"] == pytest.approx(90.0)          # first tangent runs due east
    r = [x for x in rows if x["element_type"] == "line" and x["chainage_m"] > 1300][0]
    assert r["bearing_deg"] == pytest.approx((90.0 - math.degrees(math.atan2(-80.0, 700.0))) % 360.0, abs=1e-6)


def test_profile_interval_threshold():
    rows = [{"ls_m": L, "ssr_vertices_m2": s} for L, s in ((0, 5.0), (20, 4.0), (40, 4.5), (60, 7.5), (80, 9.0))]
    best, lo, hi, open_hi = pipeline.profile_interval(rows, s2=1.0)      # threshold 3.84
    assert (best, lo, hi, open_hi) == (20, 0, 60, False)
    best, lo, hi, open_hi = pipeline.profile_interval(rows, s2=0.2)      # threshold 0.77
    assert (lo, hi) == (20, 40)


def test_curve_matching_respects_turn_direction():
    ref = [{"name": "C1", "x": 0.0, "y": 0.0, "sign": 1}]
    cand = [{"x": 5.0, "y": 0.0, "sign": -1}, {"x": 40.0, "y": 0.0, "sign": 1}]
    assert pipeline.match_curves(ref, cand) == {"C1": 1}
    assert pipeline.match_curves(ref, cand[:1]) == {"C1": None}


def test_curve_matching_is_one_to_one():
    ref = [{"name": "C1", "x": 0.0, "y": 0.0, "sign": 1}, {"name": "C2", "x": 60.0, "y": 0.0, "sign": 1}]
    cand = [{"x": 50.0, "y": 0.0, "sign": 1}]             # one merged curve near both
    assert pipeline.match_curves(ref, cand) == {"C1": None, "C2": 0}


def test_close_overlaps_fits_minor_arcs_and_leaves_major_curves_alone():
    a = math.radians(2.0)
    t = 1000.0 * math.tan(a / 2.0)                        # tangent length of a 2 degree arc, R 1000 m
    d = 2.0 * t - 5e-5                                    # two such arcs overlap by 0.05 mm
    pis = [(0.0, 0.0), (300.0, 0.0), (300.0 + d * math.cos(a), d * math.sin(a)), (900.0, d * math.sin(a))]
    curves = [G.Curve(1000.0), G.Curve(1000.0)]
    assert G.build(pis, curves, clamp=True).infeasibility
    radii = fit.close_overlaps(pis, curves, [True, False])
    assert radii[0] == 1000.0 and 999.99 < radii[1] < 1000.0
    lay = G.build(pis, [G.Curve(R) for R in radii])       # raises if any overlap is left
    assert 0.0 <= min(lay.tangent_lengths) < 1e-6
    assert all(e.length > 1e-6 for e in lay.alignment.elements)      # no zero-length tangent for the exports
