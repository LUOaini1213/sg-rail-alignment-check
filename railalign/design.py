"""Cant, cant deficiency, transition and speed checks against LTA CDC E/GD/09/106/A3
Chapter 2 (clause numbers in data/criteria/lta_cdc_a3_ch2.json).

Units: cant D, deficiency I in mm; radius R and lengths in m; speed V in km/h.
Two limit sets are used throughout:
  "desirable" - Maximum applied cant, Maximum cant deficiency, Desirable transition length
                (35 mm/s rates, cant gradient 1:8V)            [cl. 2.2.2.13, 2.2.2.14, 2.2.3.5-2.2.3.7]
  "absolute"  - Absolute maximum cant / deficiency, Minimum transition length
                (50 / 55 mm/s rates, 5VD/1000, gradient <= 1:500) [same clauses]
"""
import json
import math
from dataclasses import dataclass

from . import config as C


def load_criteria(path=None):
    with open(path or (C.ROOT / C.CRITERIA), encoding="utf-8") as f:
        return json.load(f)


def equilibrium_cant(V, R, const):
    """D_eq = const V^2 / R (cl. 2.2.2.12), unrounded."""
    return const * V * V / R


def round_half_up(x):
    return int(math.floor(x + 0.5))


def round_up_5(x):
    """Applied cant rounded up in 5 mm steps (cl. 2.2.2.12)."""
    return int(5 * math.ceil(x / 5.0 - 1e-12))


def lateral_acceleration(I, crit):
    """a_q = I g / s (cl. 2.2.2.14)."""
    f = crit["lateral_acceleration_formula"]
    return I * f["g_ms2"] / f["track_centres_mm"]


def speed_for_total_cant(R, total_mm, const):
    """Speed at which D + I equals total_mm on radius R."""
    return math.sqrt(max(total_mm, 0.0) * R / const)


@dataclass
class Limits:
    level: str
    d_max: float          # applied cant (mm)
    i_max: float          # cant deficiency (mm)
    rate_d: float         # mm/s
    rate_i: float         # mm/s
    grad_k: float         # transition >= grad_k V D / 1000 (8 desirable, 5 minimum)
    grad_abs: float       # cant gradient never steeper than 1:grad_abs (500)
    lt_abs_min: float     # m


def limits(crit, track_form, level):
    cant = crit["applied_cant_max_mm"][track_form]
    dfc = crit["cant_deficiency_plain_line_mm"]
    rd = crit["rate_of_change_of_cant_mm_s"]
    ri = crit["rate_of_change_of_cant_deficiency_mm_s"]
    lt = crit["transition_length_m"]
    grad_abs = float(crit["cant_gradient"]["absolute_maximum_1_in"])
    if level == "desirable":
        return Limits(level, cant["maximum"], dfc["maximum"], rd["maximum"], ri["maximum"],
                      float(lt["gradient_factor_desirable"]), grad_abs, lt["absolute_minimum"])
    if level == "absolute":
        return Limits(level, cant["absolute_maximum"], dfc["absolute_maximum"], rd["absolute_maximum"], ri["absolute_maximum"],
                      float(lt["gradient_factor_minimum"]), grad_abs, lt["absolute_minimum"])
    raise ValueError(level)


def transition_length_required(V, D, I, lim):
    """Limiting transition length (cl. 2.2.3.7): max of the cant-gradient, rate-of-change-of-cant
    and rate-of-change-of-deficiency terms, and the absolute minimum."""
    I = max(I, 0.0)
    return max(lim.grad_k * V * D / 1000.0, V * D / (lim.rate_d * 3.6), V * I / (lim.rate_i * 3.6), lim.lt_abs_min)


def rates(V, D, I, L):
    """dD/dt, dI/dt (mm/s) and cant gradient 1:n over a transition of length L run linearly."""
    if L <= 0:
        return float("inf"), float("inf"), 0.0
    v = V / 3.6
    return v * D / L, v * max(I, 0.0) / L, (1000.0 * L / D) if D > 0 else float("inf")


@dataclass
class SpeedResult:
    speed: float            # km/h, permissible by geometry under the limit set
    applied_cant: int       # mm, 5 mm steps
    deficiency: float       # mm at that speed
    governing: str
    transitions_used: bool


def _transition_ok(V, D, R, lengths, lim, const):
    I = equilibrium_cant(V, R, const) - D
    for L in lengths:
        if L < transition_length_required(V, D, I, lim) - 1e-9:
            return False
    return True


def permissible_speed(R, ls_in, ls_out, crit, track_form="concrete", level="desirable", v_cap=200.0):
    """Highest speed for a curve of radius R with entry/exit clothoids ls_in, ls_out.

    The applied cant D is chosen (0..max in 5 mm steps) to maximise the speed subject to:
    D + I <= D + I_max (deficiency), transition length >= cl. 2.2.3.7 for both transitions,
    cant gradient no steeper than 1:500. A curve whose shorter transition is below the 20 m
    absolute minimum is treated as having no transition: D = 0 and I < 30 mm (cl. 2.2.3.2).
    """
    lim = limits(crit, track_form, level)
    const = crit["equilibrium_cant"]["constant"]
    lengths = [ls_in, ls_out]
    if min(lengths) < lim.lt_abs_min:
        i_lim = crit["transition_required_if_deficiency_mm"]["value"]
        v = speed_for_total_cant(R, i_lim, const)
        return SpeedResult(v, 0, float(i_lim), "no transition >= %g m: I < %g mm (cl. 2.2.3.2)" % (lim.lt_abs_min, i_lim), False)
    best = None
    for D in range(0, int(lim.d_max) + 1, 5):
        if D > min(lengths) * 1000.0 / lim.grad_abs:
            break
        v_hi = speed_for_total_cant(R, D + lim.i_max, const)
        if _transition_ok(v_hi, D, R, lengths, lim, const):
            v, gov = v_hi, "cant deficiency %g mm" % lim.i_max
        else:
            lo, hi = 0.0, v_hi
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                if _transition_ok(mid, D, R, lengths, lim, const):
                    lo = mid
                else:
                    hi = mid
            v = lo
            gov = _governing_transition(v, D, R, lengths, lim, const)
        v = min(v, v_cap)
        if best is None or v > best.speed + 1e-9:
            best = SpeedResult(v, D, equilibrium_cant(v, R, const) - D, gov, True)
    return best


def _governing_transition(V, D, R, lengths, lim, const):
    I = max(equilibrium_cant(V, R, const) - D, 0.0)
    L = min(lengths)
    terms = {
        "cant gradient %gVD/1000" % lim.grad_k: lim.grad_k * V * D / 1000.0,
        "rate of change of cant %g mm/s" % lim.rate_d: V * D / (lim.rate_d * 3.6),
        "rate of change of deficiency %g mm/s" % lim.rate_i: V * I / (lim.rate_i * 3.6),
    }
    name = max(terms, key=terms.get)
    return "transition %.1f m: %s" % (L, name)


def cant_table(R, D, ls_in, ls_out, crit, speeds):
    """Equilibrium cant, deficiency/excess, lateral acceleration and transition rates for an
    applied cant D at each speed (cl. 2.2.2.12-2.2.2.14, 2.2.3.5-2.2.3.6)."""
    const = crit["equilibrium_cant"]["constant"]
    dfc = crit["cant_deficiency_plain_line_mm"]
    rd = crit["rate_of_change_of_cant_mm_s"]
    ri = crit["rate_of_change_of_cant_deficiency_mm_s"]
    L = min(ls_in, ls_out)
    rows = []
    for V in speeds:
        deq = round_half_up(equilibrium_cant(V, R, const))
        I = deq - D
        dDdt, dIdt, grad = rates(V, D, I, L)
        rows.append({
            "speed_kmh": V, "equilibrium_cant_mm": deq, "applied_cant_mm": D,
            "cant_deficiency_mm": max(I, 0), "cant_excess_mm": max(-I, 0),
            "lateral_acc_ms2": round(lateral_acceleration(max(I, 0), crit), 3),
            "deficiency_ok_max": I <= dfc["maximum"], "deficiency_ok_abs": I <= dfc["absolute_maximum"],
            "dDdt_mm_s": round(dDdt, 1), "dIdt_mm_s": round(dIdt, 1),
            "rates_ok_max": dDdt <= rd["maximum"] and dIdt <= ri["maximum"],
            "rates_ok_abs": dDdt <= rd["absolute_maximum"] and dIdt <= ri["absolute_maximum"],
        })
    return rows


def shift(ls, R):
    """Shift estimate L^2 / 24R (cl. 2.2.3.4), metres."""
    return ls * ls / (24.0 * R)
