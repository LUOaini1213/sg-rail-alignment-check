"""Cant / speed / transition arithmetic against hand calculations and the CDC tables."""
import math

import pytest

from railalign import design as D

CRIT = D.load_criteria()
K = CRIT["equilibrium_cant"]["constant"]


def test_transcribed_constants():
    assert K == 11.82                                         # cl. 2.2.2.12
    assert CRIT["track_gauge_mm"]["value"] == 1435
    assert CRIT["applied_cant_max_mm"]["concrete"] == {"maximum": 125, "absolute_maximum": 150}
    assert CRIT["applied_cant_max_mm"]["ballasted"] == {"maximum": 110, "absolute_maximum": 125}
    assert CRIT["radius_min_m"]["mainline_aboveground"] == {"minimum": 500, "absolute_minimum": 400}


def test_equilibrium_cant_hand_values():
    # 11.82 * 80^2 / 500 = 151.296 mm -> 151 (rounded to whole mm, cl. 2.2.2.12)
    assert D.equilibrium_cant(80, 500, K) == pytest.approx(151.296)
    assert D.round_half_up(D.equilibrium_cant(80, 500, K)) == 151
    # 11.82 * 60^2 / 350 = 121.577... -> 122
    assert D.round_half_up(D.equilibrium_cant(60, 350, K)) == 122
    assert D.round_half_up(10.5) == 11 and D.round_half_up(10.49) == 10


def test_applied_cant_rounds_up_in_5mm_steps():
    assert [D.round_up_5(v) for v in (0, 0.1, 5, 101, 104.99, 105, 121.6)] == [0, 5, 5, 105, 105, 105, 125]


def test_lateral_acceleration_formula():
    """a_q = I g / s with g = 9.81 m/s2 and s = 1500 mm (cl. 2.2.2.14): hand values."""
    assert D.lateral_acceleration(100, CRIT) == pytest.approx(0.654)        # 100 * 9.81 / 1500
    assert D.lateral_acceleration(110, CRIT) == pytest.approx(0.7194)       # 110 * 9.81 / 1500
    assert D.lateral_acceleration(0, CRIT) == 0.0


def test_speed_for_total_cant():
    # sqrt(350 * (125 + 100) / 11.82) = 81.62 km/h
    assert D.speed_for_total_cant(350, 225, K) == pytest.approx(math.sqrt(350 * 225 / 11.82))
    assert D.speed_for_total_cant(350, 225, K) == pytest.approx(81.62, abs=0.01)


def test_transition_length_terms():
    lim = D.limits(CRIT, "concrete", "desirable")
    # V=80, D=125, I=100: 8VD/1000 = 80.0; VD/(35*3.6) = 79.37; VI/(35*3.6) = 63.49 -> 80.0
    assert D.transition_length_required(80, 125, 100, lim) == pytest.approx(80.0)
    # deficiency term governs when I > D: V=80, D=40, I=120 -> 80*120/126 = 76.19
    assert D.transition_length_required(80, 40, 120, lim) == pytest.approx(80 * 120 / 126.0)
    # absolute minimum 20 m governs at low speed
    assert D.transition_length_required(20, 10, 10, lim) == 20.0
    lim_a = D.limits(CRIT, "concrete", "absolute")
    # minimum row: 5VD/1000 = 50.0; VD/(50*3.6) = 55.56; VI/(55*3.6) = 40.4 -> 55.56
    assert D.transition_length_required(80, 125, 100, lim_a) == pytest.approx(80 * 125 / 180.0)


def test_rates_over_a_transition():
    dDdt, dIdt, grad = D.rates(72.0, 100.0, 50.0, 80.0)
    assert dDdt == pytest.approx(20.0 * 100 / 80)          # 72 km/h = 20 m/s
    assert dIdt == pytest.approx(20.0 * 50 / 80)
    assert grad == pytest.approx(800.0)                     # 1:800


@pytest.mark.parametrize("R,L,level", [(350, 60, "desirable"), (350, 40, "absolute"), (420, 90, "desirable"), (500, 80, "absolute")])
def test_permissible_speed_is_feasible_and_maximal(R, L, level):
    """At the returned speed every constraint holds; 1 % faster, no 5 mm cant step works."""
    lim = D.limits(CRIT, "concrete", level)
    sp = D.permissible_speed(R, L, L, CRIT, "concrete", level)

    def ok(V, Dc):
        I = D.equilibrium_cant(V, R, K) - Dc
        return (Dc <= lim.d_max and I <= lim.i_max + 1e-9 and Dc <= L * 1000 / lim.grad_abs
                and L >= D.transition_length_required(V, Dc, I, lim) - 1e-6)

    assert ok(sp.speed, sp.applied_cant)
    assert not any(ok(sp.speed * 1.01, Dc) for Dc in range(0, int(lim.d_max) + 1, 5))


def test_permissible_speed_hand_case():
    """R = 350 m, 60 m clothoids, Maximum limits: the rate of change of cant deficiency
    (35 mm/s) and the 100 mm deficiency limit meet at D = 95 mm, V = 75.9 km/h."""
    sp = D.permissible_speed(350, 60, 60, CRIT, "concrete", "desirable")
    assert sp.applied_cant == 95
    assert sp.speed == pytest.approx(75.9, abs=0.05)
    assert "deficiency" in sp.governing


def test_curve_without_transition_is_limited_to_30mm_deficiency():
    sp = D.permissible_speed(350, 10, 10, CRIT, "concrete", "desirable")
    assert sp.applied_cant == 0 and not sp.transitions_used
    assert sp.speed == pytest.approx(math.sqrt(30 * 350 / 11.82))


def test_cant_table_rows():
    rows = D.cant_table(400, 125, 80, 80, CRIT, [60, 90])
    r60, r90 = rows
    assert r60["equilibrium_cant_mm"] == round(11.82 * 3600 / 400)      # 106 -> excess 19
    assert r60["cant_excess_mm"] == 125 - 106 and r60["cant_deficiency_mm"] == 0
    assert r90["equilibrium_cant_mm"] == 239 and r90["cant_deficiency_mm"] == 114
    assert not r90["deficiency_ok_abs"]


def test_shift_estimate():
    assert D.shift(60, 350) == pytest.approx(3600 / 8400)
