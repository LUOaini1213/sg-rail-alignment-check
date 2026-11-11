"""Horizontal alignment geometry: tangents, circular arcs and clothoid transitions.

Conventions
  x = SVY21 easting, y = SVY21 northing (metres).
  theta: heading in radians, anticlockwise from +x (grid east).
  k: signed curvature (1/m); k > 0 turns left (anticlockwise), k < 0 turns right.
  Whole-circle bearing (clockwise from grid north) = 90 deg - theta.

Every element has heading theta(t) = theta0 + k0*t + (k1 - k0)*t^2/(2L), so the position is
x0 + integral(cos theta), y0 + integral(sin theta). Lines and arcs use closed forms; clothoids
are integrated with 5-point Gauss-Legendre on sub-intervals of at most 2 m. The tests compare
this with the clothoid series printed in LTA CDC (E/GD/09/106/A3) Figure 2.1.

The PI-based layout (tangent intersection points + radius + entry/exit transition lengths)
follows the usual unequal-transition formulas; the tests check that the integrated geometry
closes on the tangents they predict.
"""
import math
from dataclasses import dataclass, field

import numpy as np

_GL_X = np.array([-0.9061798459386640, -0.5384693101056831, 0.0, 0.5384693101056831, 0.9061798459386640])
_GL_W = np.array([0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891])
_GL_STEP = 2.0


def wrap_pi(a):
    """Angle wrapped to (-pi, pi]."""
    return math.atan2(math.sin(a), math.cos(a))


def bearing_deg(theta):
    """Whole-circle bearing (degrees clockwise from grid north) of heading theta."""
    return (90.0 - math.degrees(theta)) % 360.0


def dms(deg, places=1):
    """Degrees -> 'DDDdMM'SS.s"' string (seconds to `places` decimals)."""
    sec_total = round(deg * 3600.0, places) % (360 * 3600)
    d = int(sec_total // 3600)
    m = int((sec_total - d * 3600) // 60)
    s = sec_total - d * 3600 - m * 60
    return "%03dd%02d'%0*.*f\"" % (d, m, 3 + places, places, s)


@dataclass(frozen=True)
class Element:
    kind: str          # "line" | "spiral" | "arc"
    sta0: float        # chainage at start (m)
    length: float      # (m), > 0
    x0: float
    y0: float
    theta0: float
    k0: float          # signed curvature at start (1/m)
    k1: float          # signed curvature at end (1/m)
    label: str = ""

    @property
    def sta1(self):
        return self.sta0 + self.length

    @property
    def dk(self):
        return (self.k1 - self.k0) / self.length

    def heading(self, t):
        return self.theta0 + self.k0 * t + 0.5 * self.dk * t * t

    def curvature(self, t):
        return self.k0 + self.dk * t

    def xy(self, t):
        """Position at distance t (scalar or array) from the element start."""
        t = np.asarray(t, dtype=float)
        if self.kind == "line":
            return self.x0 + t * math.cos(self.theta0), self.y0 + t * math.sin(self.theta0)
        if self.kind == "arc":
            k = self.k0
            th = self.theta0 + k * t
            return (self.x0 + (np.sin(th) - math.sin(self.theta0)) / k,
                    self.y0 - (np.cos(th) - math.cos(self.theta0)) / k)
        return self._spiral_xy(t)

    def _spiral_xy(self, t):
        scalar = t.ndim == 0
        tt = np.atleast_1d(t)
        n = np.maximum(1, np.ceil(np.abs(tt) / _GL_STEP)).astype(int)
        nmax = int(n.max())
        h = tt / n                                            # sub-interval length per sample
        j = np.arange(nmax)
        # nodes u[i, j, q] = h_i * (j + (xq + 1)/2), masked where j >= n_i
        u = h[:, None, None] * (j[None, :, None] + (_GL_X[None, None, :] + 1.0) / 2.0)
        mask = (j[None, :] < n[:, None])[:, :, None]
        th = self.theta0 + self.k0 * u + 0.5 * self.dk * u * u
        w = _GL_W[None, None, :] * mask
        sx = (w * np.cos(th)).sum(axis=(1, 2)) * h / 2.0
        sy = (w * np.sin(th)).sum(axis=(1, 2)) * h / 2.0
        x, y = self.x0 + sx, self.y0 + sy
        if scalar:
            return float(x[0]), float(y[0])
        return x, y

    def end(self):
        x, y = self.xy(self.length)
        return float(x), float(y), self.heading(self.length)


class Alignment:
    """A chained sequence of elements with continuous chainage."""

    def __init__(self, elements, keypoints=None, curves=None):
        if not elements:
            raise ValueError("empty alignment")
        self.elements = list(elements)
        self.keypoints = keypoints or []
        self.curves = curves or []
        self.sta_start = self.elements[0].sta0
        self.length = float(sum(e.length for e in self.elements))
        self.sta_end = self.sta_start + self.length
        self._starts = np.array([e.sta0 for e in self.elements])

    def locate(self, sta):
        if sta < self.sta_start - 1e-9 or sta > self.sta_end + 1e-9:
            raise ValueError("chainage %.3f outside %.3f..%.3f" % (sta, self.sta_start, self.sta_end))
        i = int(np.searchsorted(self._starts, sta, side="right") - 1)
        i = min(max(i, 0), len(self.elements) - 1)
        e = self.elements[i]
        return i, min(max(sta - e.sta0, 0.0), e.length)

    def at(self, sta):
        """(x, y, theta, k) at chainage sta."""
        i, t = self.locate(sta)
        e = self.elements[i]
        x, y = e.xy(t)
        return float(x), float(y), e.heading(t), e.curvature(t)

    def sample(self, step):
        """Dense samples (chainage, x, y, theta, k, element index), including every element end."""
        out = {k: [] for k in ("sta", "x", "y", "theta", "k", "elem")}
        for i, e in enumerate(self.elements):
            n = max(1, int(math.ceil(e.length / step)))
            t = np.linspace(0.0, e.length, n + 1)
            if i < len(self.elements) - 1:
                t = t[:-1]
            x, y = e.xy(t)
            out["sta"].append(e.sta0 + t)
            out["x"].append(np.atleast_1d(x))
            out["y"].append(np.atleast_1d(y))
            out["theta"].append(e.heading(t))
            out["k"].append(e.curvature(t))
            out["elem"].append(np.full(len(t), i))
        return {k: np.concatenate(v) for k, v in out.items()}

    def at_many(self, sta):
        """Vectorised (x, y, theta, k) at an array of chainages (clamped to the alignment)."""
        sta = np.clip(np.atleast_1d(np.asarray(sta, float)), self.sta_start, self.sta_end)
        idx = np.clip(np.searchsorted(self._starts, sta, side="right") - 1, 0, len(self.elements) - 1)
        x, y, th, k = (np.empty_like(sta) for _ in range(4))
        for i in np.unique(idx):
            m = idx == i
            e = self.elements[i]
            t = np.clip(sta[m] - e.sta0, 0.0, e.length)
            xx, yy = e.xy(t)
            x[m], y[m], th[m], k[m] = xx, yy, e.heading(t), e.curvature(t)
        return x, y, th, k

    def project(self, px, py, iterations=5, coarse=5.0):
        """Exact projection of points onto the alignment: (chainage, signed offset, left +).

        Starts from the nearest `coarse`-metre sample and refines all points together with
        Newton steps s <- s + g / (1 - k d), g = (P - C(s)).T(s), d = (P - C(s)).N(s).
        The result is smooth in the alignment parameters (needed for finite differences).
        """
        px = np.atleast_1d(np.asarray(px, float))
        py = np.atleast_1d(np.asarray(py, float))
        smp = self.sample(coarse)
        d2 = (smp["x"][None, :] - px[:, None]) ** 2 + (smp["y"][None, :] - py[:, None]) ** 2 \
            if len(px) * len(smp["x"]) < 4e6 else None
        if d2 is not None:
            s = smp["sta"][np.argmin(d2, axis=1)]
        else:
            from scipy.spatial import cKDTree
            _, i0 = cKDTree(np.column_stack([smp["x"], smp["y"]])).query(np.column_stack([px, py]))
            s = smp["sta"][i0]
        for _ in range(iterations):
            x, y, th, k = self.at_many(s)
            dx, dy = px - x, py - y
            c, sn = np.cos(th), np.sin(th)
            g = dx * c + dy * sn
            d = -dx * sn + dy * c
            s = np.clip(s + g / (1.0 - k * d), self.sta_start, self.sta_end)
        x, y, th, _ = self.at_many(s)
        return s, -(px - x) * np.sin(th) + (py - y) * np.cos(th)


# ----------------------------------------------------------------------------- clothoid helpers

def clothoid_local(ls, radius):
    """End point (X along the start tangent, Y towards the curve centre) and end angle of an
    entry clothoid of length ls running from curvature 0 to 1/radius."""
    if ls <= 0.0:
        return 0.0, 0.0, 0.0
    e = Element("spiral", 0.0, ls, 0.0, 0.0, 0.0, 0.0, 1.0 / radius)
    x, y, th = e.end()
    return x, y, th


def shift_and_k(ls, radius):
    """Shift p of the circle and abscissa k of the shifted tangent point for an entry clothoid."""
    if ls <= 0.0:
        return 0.0, 0.0
    X, Y, th = clothoid_local(ls, radius)
    return Y - radius * (1.0 - math.cos(th)), X - radius * math.sin(th)


def clothoid_series_lta(d, ls, radius, terms=5):
    """Clothoid coordinates from the series in LTA CDC E/GD/09/106/A3 Figure 2.1:
    theta = L/2R, a = (d/L)^2 theta,
    X = d[1 - a^2/10 + a^4/216 - a^6/9360 + a^8/685440],
    Y = d[a/3 - a^3/42 + a^5/1320 - a^7/75600 + a^9/6894720].
    Used only as an independent check of the numerical integration."""
    theta = ls / (2.0 * radius)
    a = (d / ls) ** 2 * theta
    X = d * (1 - a ** 2 / 10 + a ** 4 / 216 - a ** 6 / 9360 + a ** 8 / 685440)
    Y = d * (a / 3 - a ** 3 / 42 + a ** 5 / 1320 - a ** 7 / 75600 + a ** 9 / 6894720)
    return X, Y


# ----------------------------------------------------------------------------- PI layout

@dataclass
class Curve:
    radius: float
    ls_in: float = 0.0
    ls_out: float = 0.0
    name: str = ""


@dataclass
class CurveLayout:
    delta: float          # signed deflection (rad), > 0 left
    t_in: float           # PI -> TS distance along the incoming tangent
    t_out: float          # PI -> ST distance along the outgoing tangent
    arc_length: float     # circular arc length (may be < 0 if infeasible)
    p_in: float
    p_out: float
    theta_in: float       # heading of the incoming tangent
    theta_out: float


def curve_layout(pi_prev, pi, pi_next, c):
    tin = math.atan2(pi[1] - pi_prev[1], pi[0] - pi_prev[0])
    tout = math.atan2(pi_next[1] - pi[1], pi_next[0] - pi[0])
    delta = wrap_pi(tout - tin)
    ad = abs(delta)
    R = c.radius
    p1, k1 = shift_and_k(c.ls_in, R)
    p2, k2 = shift_and_k(c.ls_out, R)
    if ad < 1e-12:
        t_in, t_out = k1, k2
    else:
        t_in = k1 + (R + p2) / math.sin(ad) - (R + p1) / math.tan(ad)
        t_out = k2 + (R + p1) / math.sin(ad) - (R + p2) / math.tan(ad)
    arc = R * (ad - c.ls_in / (2.0 * R) - c.ls_out / (2.0 * R))
    return CurveLayout(delta, t_in, t_out, arc, p1, p2, tin, tout)


@dataclass
class Layout:
    alignment: "Alignment"
    tangent_lengths: list      # len(curves) + 1
    curve_layouts: list
    infeasibility: list = field(default_factory=list)   # negative lengths that were clamped


def build(pis, curves, sta_start=0.0, clamp=False, names=None):
    """Build an alignment from PIs [P0, PI_1, ..., PI_n, P_end] and n Curve specs.

    With clamp=True, negative tangent / arc lengths are clamped to zero and reported in
    Layout.infeasibility instead of raising (used inside the optimiser).
    """
    pis = [tuple(map(float, p)) for p in pis]
    n = len(curves)
    if len(pis) != n + 2:
        raise ValueError("need len(curves) + 2 points")
    lays = [curve_layout(pis[i], pis[i + 1], pis[i + 2], curves[i]) for i in range(n)]
    tangents, bad = [], []
    prev_out = 0.0
    for i in range(n + 1):
        seg = math.dist(pis[i], pis[i + 1])
        nxt_in = lays[i].t_in if i < n else 0.0
        tangents.append(seg - prev_out - nxt_in)
        prev_out = lays[i].t_out if i < n else 0.0
    for v in tangents + [l.arc_length for l in lays]:
        if v < 0.0:
            bad.append(v)
    if bad and not clamp:
        raise ValueError("infeasible layout: negative tangent/arc length %s" % bad)

    elements, keypoints = [], []
    x, y = pis[0]
    theta = math.atan2(pis[1][1] - pis[0][1], pis[1][0] - pis[0][0])
    sta = float(sta_start)
    keypoints.append(("POB", sta, x, y))

    def add(kind, length, k0, k1, label):
        nonlocal x, y, theta, sta
        if length <= 1e-9:
            return
        e = Element(kind, sta, float(length), x, y, theta, k0, k1, label)
        elements.append(e)
        x, y, theta = e.end()
        sta = e.sta1

    for i in range(n + 1):
        if i > 0:
            # anchor the tangent at the ST given by the PI formulas (equal to the integrated
            # end of the previous curve for a feasible layout; keeps an infeasible trial
            # layout local instead of shifting everything downstream)
            lp = lays[i - 1]
            x = pis[i][0] + lp.t_out * math.cos(lp.theta_out)
            y = pis[i][1] + lp.t_out * math.sin(lp.theta_out)
            theta = lp.theta_out
        add("line", max(tangents[i], 0.0), 0.0, 0.0, "T%d" % i)
        if i == n:
            break
        c, lay = curves[i], lays[i]
        name = (names[i] if names else c.name) or "C%d" % (i + 1)
        sgn = 1.0 if lay.delta >= 0 else -1.0
        k = sgn / c.radius
        x = pis[i + 1][0] - lay.t_in * math.cos(lay.theta_in)      # TS from the PI formulas
        y = pis[i + 1][1] - lay.t_in * math.sin(lay.theta_in)
        theta = lay.theta_in
        has_sp = c.ls_in > 1e-9 or c.ls_out > 1e-9
        keypoints.append(("TS" if has_sp else "TC", sta, x, y, name))
        add("spiral", c.ls_in, 0.0, k, name + ".S1")
        if c.ls_in > 1e-9:
            keypoints.append(("SC", sta, x, y, name))
        add("arc", max(lay.arc_length, 0.0), k, k, name + ".C")
        if c.ls_out > 1e-9:
            keypoints.append(("CS", sta, x, y, name))
        add("spiral", c.ls_out, k, 0.0, name + ".S2")
        keypoints.append(("ST" if has_sp else "CT", sta, x, y, name))
    keypoints.append(("POE", sta, x, y))
    al = Alignment(elements, keypoints, curves)
    return Layout(al, tangents, lays, bad)
