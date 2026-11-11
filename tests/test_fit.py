"""Reconstruction on a synthetic track whose true geometry is known."""
import math

import numpy as np
import pytest

from railalign import fit
from railalign import geometry as G

TRUE_PIS = [(0.0, 0.0), (900.0, 0.0), (1500.0, 520.0), (2600.0, 560.0)]
TRUE = [G.Curve(400.0, 60.0, 60.0), G.Curve(650.0, 40.0, 40.0)]


def synthetic(noise=0.0, seed=1):
    al = G.build(TRUE_PIS, TRUE).alignment
    rng = np.random.default_rng(seed)
    s, sta = al.sta_start, []
    while s < al.sta_end:
        sta.append(s)
        s += rng.uniform(20.0, 45.0)
    sta.append(al.sta_end)
    x, y, _, _ = al.at_many(np.array(sta))
    return al, x + rng.normal(0, noise, len(x)), y + rng.normal(0, noise, len(y))


def test_detect_finds_both_curves_with_their_turn_and_deflection():
    al, x, y = synthetic()
    regs = fit.detect(x, y)
    major = [r for r in regs if r.major]
    assert len(major) == 2
    lay = G.build(TRUE_PIS, TRUE)
    for r, c in zip(major, lay.curve_layouts):
        assert math.copysign(1, r.delta) == math.copysign(1, c.delta)
        assert abs(math.degrees(r.delta - c.delta)) < 2.0


def test_densify_keeps_vertices_and_limits_gaps():
    x = np.array([0.0, 10.0, 47.0, 47.0 + 3.0])
    y = np.array([0.0, 0.0, 0.0, 4.0])
    dx, dy = fit.densify(x, y, 5.0)
    for vx, vy in zip(x, y):
        assert np.min(np.hypot(dx - vx, dy - vy)) < 1e-12
    assert np.max(np.hypot(np.diff(dx), np.diff(dy))) <= 5.0 + 1e-12
    assert fit.densify(x, y, 0.0)[0].tolist() == x.tolist()


@pytest.fixture(scope="module")
def clean_fit():
    al, x, y = synthetic(0.0)
    regs, res, prof = fit.reconstruct(x, y, grid=(0, 20, 40, 60, 80, 100), dense_cov=False)
    return al, x, y, regs, res, prof


def test_clean_synthetic_recovers_radii_and_transitions(clean_fit):
    al, x, y, regs, res, prof = clean_fit
    major = [c for c, r in zip(res.curves, regs) if r.major]
    assert len(major) == 2
    for c, t in zip(major, TRUE):
        assert c.radius == pytest.approx(t.radius, rel=1e-4)
        assert c.ls_in == t.ls_in                         # the true length is on the grid
    _, off = res.alignment.project(x, y)
    assert np.sqrt(np.mean(off ** 2)) < 1e-6


def test_profile_prefers_lengths_near_the_truth(clean_fit):
    al, x, y, regs, res, prof = clean_fit
    idx = [i for i, r in enumerate(regs) if r.major]
    for i, t in zip(idx, TRUE):
        rows = prof[i]
        best = min(rows, key=lambda r: r["ssr_vertices_m2"])
        worst = max(rows, key=lambda r: r["ssr_vertices_m2"])
        assert best["ls_m"] == t.ls_in
        assert worst["ssr_vertices_m2"] > 5.0 * best["ssr_vertices_m2"]


def test_noisy_synthetic_radii_within_three_percent():
    al, x, y = synthetic(0.25, seed=5)
    majors = [i for i, r in enumerate(fit.detect(x, y)) if r.major]
    fixed = {i: 0.0 for i in range(majors[-1] + 1)}
    fixed.update({majors[0]: 60.0, majors[1]: 40.0})
    regs, res, _ = fit.reconstruct(x, y, spirals_fixed=fixed, dense_cov=False)
    major = [c for c, r in zip(res.curves, regs) if r.major]
    assert len(major) == 2
    for c, t in zip(major, TRUE):
        assert c.radius == pytest.approx(t.radius, rel=0.03)
    _, off = res.alignment.project(x, y)
    assert np.sqrt(np.mean(off ** 2)) < 0.4


def test_problem_masking_round_trip():
    al, x, y = synthetic(0.0)
    regs = fit.detect(x, y)
    prob = fit.make_problem(x, y, regs)
    full = prob.full0.copy()
    j = prob.i_logr
    prob.fix(j, math.log(777.0))
    v = prob.x0()
    assert len(v) == len(full) - 1 - sum(1 for r in regs if not r.major)
    f = prob.full(v)
    assert f[j] == pytest.approx(math.log(777.0))
    assert prob.unpack(v)[1][0].radius == pytest.approx(777.0)
