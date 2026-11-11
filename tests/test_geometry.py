"""Clothoid / arc / PI-layout invariants, checked against independent formulas."""
import math
import random

import numpy as np
import pytest

from railalign import geometry as G


@pytest.mark.parametrize("L,R", [(60.0, 400.0), (80.0, 350.0), (120.0, 900.0)])
def test_clothoid_integration_matches_lta_series(L, R):
    """Gauss-Legendre integration vs the series of LTA CDC A3 Figure 2.1 (independent formula)."""
    e = G.Element("spiral", 0.0, L, 0.0, 0.0, 0.0, 0.0, 1.0 / R)
    for d in (0.2 * L, 0.5 * L, 0.83 * L, L):
        X, Y = G.clothoid_series_lta(d, L, R)
        x, y = e.xy(d)
        assert math.hypot(x - X, y - Y) < 1e-9


def test_clothoid_end_angle_and_curvature_are_linear():
    L, R = 70.0, 420.0
    e = G.Element("spiral", 0.0, L, 0.0, 0.0, 0.3, 0.0, -1.0 / R)
    assert e.heading(L) - 0.3 == pytest.approx(-L / (2 * R), abs=1e-15)
    for f in (0.1, 0.5, 0.9):
        assert e.curvature(f * L) == pytest.approx(-f / R, abs=1e-15)


def test_shift_and_tangent_abscissa_series():
    """p = L^2/24R - L^4/2688R^3 + ..., k = L/2 - L^3/240R^2 + L^5/34560R^4 - ... (the omitted
    terms are below 1e-7 m for this case)."""
    L, R = 80.0, 350.0
    p, k = G.shift_and_k(L, R)
    assert p == pytest.approx(L ** 2 / (24 * R) - L ** 4 / (2688 * R ** 3), abs=1e-6)
    assert k == pytest.approx(L / 2 - L ** 3 / (240 * R ** 2) + L ** 5 / (34560 * R ** 4), abs=1e-7)
    # and the CDC estimate L^2/24R is close but not equal
    assert abs(p - L ** 2 / (24 * R)) > 3e-4


def test_arc_closed_form_matches_numerical_integration():
    k = -1.0 / 375.0
    arc = G.Element("arc", 0.0, 200.0, 10.0, 20.0, 1.1, k, k)
    num = G.Element("spiral", 0.0, 200.0, 10.0, 20.0, 1.1, k, k)    # same curvature, integrated
    for t in (13.0, 101.0, 200.0):
        assert math.dist(arc.xy(t), num.xy(t)) < 1e-9


def _layout(delta_sign=1.0, ls_in=60.0, ls_out=90.0, R=500.0):
    pis = [(0.0, 0.0), (900.0, 50.0), (1500.0, 50.0 + delta_sign * 650.0), (2500.0, 50.0 + delta_sign * 500.0)]
    curves = [G.Curve(R, ls_in, ls_out), G.Curve(600.0, 0.0, 0.0)]
    return pis, curves, G.build(pis, curves, sta_start=1000.0)


@pytest.mark.parametrize("sign", [1.0, -1.0])
def test_pi_layout_closes_on_its_tangents(sign):
    pis, curves, lay = _layout(sign)
    al = lay.alignment
    c0 = lay.curve_layouts[0]
    ts = [kp for kp in al.keypoints if kp[0] == "TS"][0]
    st = [kp for kp in al.keypoints if kp[0] == "ST"][0]
    pi = np.array(pis[1])
    uin = (pi - pis[0]) / np.linalg.norm(pi - pis[0])
    uout = (np.array(pis[2]) - pi) / np.linalg.norm(np.array(pis[2]) - pi)
    assert np.linalg.norm(np.array(ts[2:4]) - (pi - c0.t_in * uin)) < 1e-9
    # the integrated end of the exit clothoid must land on the outgoing tangent at t_out
    exit_spiral = [e for e in al.elements if e.label == "C1.S2"][0]
    x, y, th = exit_spiral.end()
    assert np.linalg.norm(np.array([x, y]) - (pi + c0.t_out * uout)) < 1e-9
    assert math.isclose(math.cos(th), uout[0], abs_tol=1e-12) and math.isclose(math.sin(th), uout[1], abs_tol=1e-12)
    end = al.at(al.sta_end)
    assert math.dist(end[:2], pis[-1]) < 1e-9
    assert np.allclose(st[2:4], (x, y), atol=1e-9)


def test_unequal_transitions_use_the_asymmetric_formulas():
    """t_in = k1 + (R + p2)/sin|D| - (R + p1)/tan|D|, t_out = k2 + (R + p1)/sin|D| - (R + p2)/tan|D|."""
    pis, curves, lay = _layout(1.0, 40.0, 120.0)
    c = lay.curve_layouts[0]
    R = 500.0
    p1, k1 = G.shift_and_k(40.0, R)
    p2, k2 = G.shift_and_k(120.0, R)
    ad = abs(c.delta)
    assert c.t_in == pytest.approx(k1 + (R + p2) / math.sin(ad) - (R + p1) / math.tan(ad), abs=1e-9)
    assert c.t_out == pytest.approx(k2 + (R + p1) / math.sin(ad) - (R + p2) / math.tan(ad), abs=1e-9)
    assert abs(c.t_in - c.t_out) > 1.0          # the asymmetry is visible in this case


@pytest.mark.parametrize("sign", [1.0, -1.0])
def test_elements_are_continuous(sign):
    _, _, lay = _layout(sign)
    els = lay.alignment.elements
    for a, b in zip(els, els[1:]):
        x, y, th = a.end()
        assert math.hypot(x - b.x0, y - b.y0) < 1e-9
        assert abs(G.wrap_pi(th - b.theta0)) < 1e-12
        assert b.sta0 == pytest.approx(a.sta1, abs=1e-9)
        if a.kind != "line" and b.kind != "line":
            assert a.curvature(a.length) == pytest.approx(b.k0, abs=1e-15)


def test_total_deflection_equals_the_pi_deflection():
    _, _, lay = _layout(1.0)
    c = lay.curve_layouts[0]
    els = [e for e in lay.alignment.elements if e.label.startswith("C1.")]
    turn = sum(e.heading(e.length) - e.theta0 for e in els)
    assert turn == pytest.approx(c.delta, abs=1e-12)
    R, l1, l2 = 500.0, 60.0, 90.0
    arc = [e for e in els if e.kind == "arc"][0]
    assert arc.length == pytest.approx(R * (abs(c.delta) - l1 / (2 * R) - l2 / (2 * R)), abs=1e-9)


def test_projection_round_trip():
    _, _, lay = _layout(-1.0)
    al = lay.alignment
    rnd = random.Random(7)
    sta = [rnd.uniform(al.sta_start + 1, al.sta_end - 1) for _ in range(200)]
    off = [rnd.uniform(-20, 20) for _ in sta]
    px, py = [], []
    for s, o in zip(sta, off):
        x, y, th, _ = al.at(s)
        px.append(x - o * math.sin(th))
        py.append(y + o * math.cos(th))
    s2, o2 = al.project(px, py)
    assert np.max(np.abs(s2 - np.array(sta))) < 1e-6
    assert np.max(np.abs(o2 - np.array(off))) < 1e-6


def test_infeasible_layout_is_rejected_unless_clamped():
    pis = [(0.0, 0.0), (100.0, 0.0), (130.0, 60.0), (300.0, 60.0)]
    curves = [G.Curve(500.0, 50.0, 50.0), G.Curve(500.0, 50.0, 50.0)]
    with pytest.raises(ValueError):
        G.build(pis, curves)
    lay = G.build(pis, curves, clamp=True)
    assert lay.infeasibility and min(lay.infeasibility) < 0


def test_bearings_and_dms():
    assert G.bearing_deg(0.0) == pytest.approx(90.0)          # heading east
    assert G.bearing_deg(math.pi / 2) == pytest.approx(0.0)    # heading north
    assert G.bearing_deg(math.pi) == pytest.approx(270.0)
    assert G.bearing_deg(-math.pi / 2) == pytest.approx(180.0)
    assert G.dms(90.5) == "090d30'00.0\""
    assert G.dms(359.99999) == "000d00'00.0\""                 # rounds up to a full circle
    assert G.dms(12.3456789) == "012d20'44.4\""
