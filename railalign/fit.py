"""Reconstruct tangents, circular arcs and clothoid transitions from a track polyline.

1. Curvature diagram: resample the OSM line every SEG_STEP_M, unwrap the heading, smooth it
   with a Gaussian of std SEG_SIGMA_M and differentiate. Same-sign stretches with
   |k| > SEG_KAPPA_MIN that turn by at least SEG_DEFLECTION_MIN_DEG become curves.
2. Initial layout: for curves turning >= MAJOR_DEFLECTION_DEG the PI is the intersection
   of straight lines fitted to the OSM line on both sides; for smaller deflections it is the
   OSM line point at mid-curve. Radii start from the curvature plateau.
3. Global least squares: all PIs (each within PI_MOVE_MAX_M of its start), both end points
   (normal offset only) and the radii of curves turning >= MAJOR_DEFLECTION_DEG are adjusted
   together to minimise the lateral offsets of the OSM vertices from the alignment (exact
   projection). Between vertices the OSM line is a straight chord: it carries no curvature
   information and, on a curve, lies inside the arc, so it is not used as data in the
   baseline (densified-line fits are a sensitivity variant). Clothoid lengths are held
   during the fit and chosen per curve from a local grid profile (stage B in reconstruct).
   Smaller curves are plain arcs with an ASSUMED radius (config.R_MINOR_ASSUMED_M): with a
   few vertices per curve their radius is not identifiable. Negative tangent or arc lengths
   are penalised.
"""
import math
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares
from scipy.sparse import lil_matrix

from . import config as C
from . import geometry as G


def chainage(x, y):
    return np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(x), np.diff(y)))])


def resample(x, y, step):
    s = chainage(x, y)
    ss = np.append(np.arange(0.0, s[-1], step), s[-1])
    return ss, np.interp(ss, s, x), np.interp(ss, s, y)


def heading_profile(x, y, step=C.SEG_STEP_M, sigma=C.SEG_SIGMA_M):
    """(s_mid, smoothed heading, curvature) of the polyline resampled every `step` metres."""
    s, xs, ys = resample(x, y, step)
    th = np.unwrap(np.arctan2(np.diff(ys), np.diff(xs)))
    sm = 0.5 * (s[:-1] + s[1:])
    ths = gaussian_filter1d(th, sigma / step, mode="nearest") if sigma > 0 else th
    return sm, ths, np.gradient(ths, sm)


@dataclass
class Region:
    s_a: float
    s_b: float
    delta: float      # signed deflection of the smoothed heading (rad)
    k_peak: float     # signed peak smoothed curvature (1/m)
    k_plateau: float  # signed 90th-percentile |k| (1/m)
    major: bool


def detect(x, y, step=C.SEG_STEP_M, sigma=C.SEG_SIGMA_M, kappa_min=C.SEG_KAPPA_MIN,
           merge_gap=C.SEG_MERGE_GAP_M, defl_min_deg=C.SEG_DEFLECTION_MIN_DEG,
           major_deg=C.MAJOR_DEFLECTION_DEG):
    sm, ths, k = heading_profile(x, y, step, sigma)
    on = np.abs(k) > kappa_min
    sg = np.sign(k)
    runs, i, n = [], 0, len(k)
    while i < n:
        if on[i]:
            j = i
            while j + 1 < n and on[j + 1] and sg[j + 1] == sg[i]:
                j += 1
            runs.append([i, j, sg[i]])
            i = j + 1
        else:
            i += 1
    merged = []
    for r in runs:
        if merged and r[2] == merged[-1][2] and sm[r[0]] - sm[merged[-1][1]] < merge_gap:
            merged[-1][1] = r[1]
        else:
            merged.append(list(r))
    out = []
    for a, b, s in merged:
        delta = float(ths[b] - ths[a])
        if abs(delta) < math.radians(defl_min_deg):
            continue
        kk = k[a:b + 1]
        out.append(Region(float(sm[a]), float(sm[b]), delta, float(kk[np.argmax(np.abs(kk))]),
                          float(s * np.percentile(np.abs(kk), 90)), abs(delta) >= math.radians(major_deg)))
    return out


# ----------------------------------------------------------------------------- initial layout

def _fit_line(px, py):
    """Orthogonal-regression line: (centroid, unit direction)."""
    c = np.array([px.mean(), py.mean()])
    m = np.column_stack([px - c[0], py - c[1]])
    _, _, vt = np.linalg.svd(m, full_matrices=False)
    return c, vt[0]


def _intersect(c1, d1, c2, d2):
    a = np.array([[d1[0], -d2[0]], [d1[1], -d2[1]]])
    t = np.linalg.solve(a, c2 - c1)
    return c1 + t[0] * d1


def densify(x, y, max_step):
    """The OSM line with extra points so that no gap exceeds max_step; keeps every vertex.
    max_step <= 0 returns the vertices only."""
    if max_step <= 0:
        return np.asarray(x, float), np.asarray(y, float)
    px, py = [x[0]], [y[0]]
    for i in range(len(x) - 1):
        L = math.hypot(x[i + 1] - x[i], y[i + 1] - y[i])
        n = max(1, int(math.ceil(L / max_step)))
        t = np.arange(1, n + 1) / n
        px.extend(x[i] + t * (x[i + 1] - x[i]))
        py.extend(y[i] + t * (y[i + 1] - y[i]))
    return np.array(px), np.array(py)


def initial_layout(x, y, regions, ls0=40.0):
    """PIs and Curve specs to start the least squares from.

    Curves turning >= MAJOR_DEFLECTION_DEG: PI = intersection of straight lines fitted to the
    (densified) OSM line on the neighbouring tangents. Smaller deflections: PI = the OSM line
    point at mid-region (intersections of nearly parallel lines are unstable)."""
    s = chainage(x, y)
    sr, xr, yr = resample(x, y, 2.0)
    bounds = [0.0] + [v for r in regions for v in (r.s_a, r.s_b)] + [s[-1]]
    lines = []
    for i in range(len(regions) + 1):
        a, b = bounds[2 * i], bounds[2 * i + 1]
        mm = (sr >= a - 1.0) & (sr <= b + 1.0)
        px, py = xr[mm], yr[mm]
        if len(px) < 2:
            j = int(np.searchsorted(sr, 0.5 * (a + b)))
            j = min(max(j, 1), len(sr) - 1)
            px, py = xr[j - 1:j + 1], yr[j - 1:j + 1]
        c, d = _fit_line(np.asarray(px), np.asarray(py))
        # orient along the direction of travel (chainage increasing)
        a2, b2 = max(a - 1.0, 0.0), min(b + 1.0, s[-1])
        along = np.array([np.interp(b2, s, x) - np.interp(a2, s, x), np.interp(b2, s, y) - np.interp(a2, s, y)])
        if np.dot(d, along) < 0:
            d = -d
        lines.append((c, d))
    p0 = lines[0][0] + np.dot([x[0], y[0]] - lines[0][0], lines[0][1]) * lines[0][1]
    pe = lines[-1][0] + np.dot([x[-1], y[-1]] - lines[-1][0], lines[-1][1]) * lines[-1][1]
    pis = [p0]
    for i, r in enumerate(regions):
        (c1, d1), (c2, d2) = lines[i], lines[i + 1]
        mid = 0.5 * (r.s_a + r.s_b)
        p_mid = np.array([np.interp(mid, s, x), np.interp(mid, s, y)])
        if r.major:
            p = _intersect(c1, d1, c2, d2)
            if np.hypot(*(p - p_mid)) > 0.5 * (r.s_b - r.s_a) + 100.0:   # implausible: fall back
                p = p_mid
        else:
            p = p_mid
        pis.append(p)
    pis.append(pe)
    curves = []
    for i, r in enumerate(regions):
        lay = G.curve_layout(pis[i], pis[i + 1], pis[i + 2], G.Curve(1000.0))
        ad = abs(lay.delta)
        R = 1.0 / max(abs(r.k_plateau), 1e-6)
        if r.major:
            ls = min(ls0, 0.4 * R * ad)
            curves.append(G.Curve(R, ls, ls))
        else:
            curves.append(G.Curve(min(max(R, 300.0), 20000.0)))
    _make_feasible(pis, curves, regions)
    return [tuple(map(float, p)) for p in pis], curves


def _make_feasible(pis, curves, regions, shrink=0.85, max_iter=200):
    for _ in range(max_iter):
        lay = G.build(pis, curves, clamp=True)
        if not lay.infeasibility:
            return
        for i, t in enumerate(lay.tangent_lengths):
            if t < 0:
                for j in (i - 1, i):
                    if 0 <= j < len(curves):
                        c = curves[j]
                        if c.ls_in > 0 or c.ls_out > 0:
                            c.ls_in *= shrink
                            c.ls_out *= shrink
                        c.radius *= shrink
        for j, l in enumerate(lay.curve_layouts):
            if l.arc_length < 0:
                curves[j].ls_in *= shrink
                curves[j].ls_out *= shrink
    raise RuntimeError("could not find a feasible initial layout")


# ----------------------------------------------------------------------------- least squares

ARC, SYM, ASYM = "arc", "sym", "asym"


class Problem:
    """Parameter vector (full): [dx, dy] per PI | start/end normal offsets | log R per curve |
    clothoid lengths (1 per 'sym' curve, 2 per 'asym' curve). Any subset can be held fixed."""

    def __init__(self, x, y, pis0, curves0, modes, names, sta_start=0.0):
        self.x = np.asarray(x, float)
        self.y = np.asarray(y, float)
        self.pis0 = [tuple(map(float, p)) for p in pis0]
        self.curves0 = curves0
        self.modes = list(modes)
        self.names = list(names)
        self.sta_start = sta_start
        self.n_pi = len(curves0)
        self.p0, self.pe = np.array(self.pis0[0]), np.array(self.pis0[-1])
        d0 = np.subtract(self.pis0[1], self.pis0[0])
        de = np.subtract(self.pis0[-1], self.pis0[-2])
        self.n0 = np.array([-d0[1], d0[0]]) / np.hypot(*d0)
        self.ne = np.array([-de[1], de[0]]) / np.hypot(*de)
        names_p, full0, lo, hi = [], [], [], []
        b = C.PI_MOVE_MAX_M
        for nm in self.names:
            names_p += [nm + ".PI_dx", nm + ".PI_dy"]
            full0 += [0.0, 0.0]
            lo += [-b, -b]
            hi += [b, b]
        names_p += ["start.normal", "end.normal"]
        full0 += [0.0, 0.0]
        lo += [-b, -b]
        hi += [b, b]
        self.i_logr = len(full0)
        for nm, c in zip(self.names, curves0):
            names_p.append(nm + ".logR")
            full0.append(math.log(c.radius))
            lo.append(math.log(C.RADIUS_BOUNDS_M[0]))
            hi.append(math.log(C.RADIUS_BOUNDS_M[1]))
        self.i_ls = []
        for nm, c, m in zip(self.names, curves0, self.modes):
            if m == SYM:
                self.i_ls.append([len(full0)])
                names_p.append(nm + ".Ls")
                full0.append(0.5 * (c.ls_in + c.ls_out))
            elif m == ASYM:
                self.i_ls.append([len(full0), len(full0) + 1])
                names_p += [nm + ".Ls_in", nm + ".Ls_out"]
                full0 += [c.ls_in, c.ls_out]
            else:
                self.i_ls.append([])
                continue
            k = len(self.i_ls[-1])
            lo += [0.0] * k
            hi += [C.SPIRAL_MAX_M] * k
        self.param_names = names_p
        self.full0 = np.array(full0)
        self.lo_full, self.hi_full = np.array(lo), np.array(hi)
        self.free = np.ones(len(full0), bool)
        self.fixed_values = self.full0.copy()

    # --- masking
    def fix(self, index, value):
        self.free[index] = False
        self.fixed_values[index] = value

    def full(self, v):
        f = self.fixed_values.copy()
        f[self.free] = v
        return f

    def x0(self):
        return self.fixed_values[self.free]

    def bounds(self):
        return self.lo_full[self.free], self.hi_full[self.free]

    # --- geometry
    def unpack_full(self, f):
        n = self.n_pi
        pis = [tuple(self.p0 + f[2 * n] * self.n0)]
        for i in range(n):
            pis.append((self.pis0[i + 1][0] + f[2 * i], self.pis0[i + 1][1] + f[2 * i + 1]))
        pis.append(tuple(self.pe + f[2 * n + 1] * self.ne))
        curves = []
        for i in range(n):
            R = math.exp(f[self.i_logr + i])
            ls = [float(f[j]) for j in self.i_ls[i]]
            if len(ls) == 1:
                ls = ls * 2
            elif not ls:
                ls = [0.0, 0.0]
            curves.append(G.Curve(R, ls[0], ls[1], self.names[i]))
        return pis, curves

    def unpack(self, v):
        return self.unpack_full(self.full(v))

    def layout(self, v, clamp=True):
        pis, curves = self.unpack(v)
        return G.build(pis, curves, sta_start=self.sta_start, clamp=clamp, names=self.names)

    def residuals(self, v):
        lay = self.layout(v)
        off = lay.alignment.project(self.x, self.y)[1]
        pen = [min(t, 0.0) for t in lay.tangent_lengths] + [min(l.arc_length, 0.0) for l in lay.curve_layouts]
        return np.concatenate([off, 10.0 * np.array(pen)])

    def sparsity(self, v, margin=80.0):
        """Which residuals each free parameter can touch (chainage windows of the current layout)."""
        lay = self.layout(v)
        al = lay.alignment
        sta, _ = al.project(self.x, self.y)
        n = self.n_pi
        ts = [kp[1] for kp in al.keypoints if kp[0] in ("TS", "TC")]
        st = [kp[1] for kp in al.keypoints if kp[0] in ("ST", "CT")]
        m = len(self.x)
        J = lil_matrix((m + (n + 1) + n, len(self.full0)), dtype=int)

        def rows(i0, i1):
            a = al.sta_start if i0 < 0 else ts[i0]
            b = al.sta_end if i1 > n - 1 else st[i1]
            return list(np.nonzero((sta >= a - margin) & (sta <= b + margin))[0])

        def pen_rows(cidx):
            out = [m + t for t in range(n + 1) if (t - 1) in cidx or t in cidx]
            return out + [m + n + 1 + c for c in cidx if 0 <= c < n]

        def mark(cols, rr):
            for c in cols:
                for r in rr:
                    J[r, c] = 1

        for i in range(n):
            mark((2 * i, 2 * i + 1), rows(i - 1, i + 1) + pen_rows({i - 1, i, i + 1}))
            mark([self.i_logr + i] + self.i_ls[i], rows(i, i) + pen_rows({i}))
        mark([2 * n], rows(-1, 0) + pen_rows({0}))
        mark([2 * n + 1], rows(n - 1, n) + pen_rows({n - 1}))
        return J.tocsc()[:, np.nonzero(self.free)[0]]


@dataclass
class FitResult:
    problem: Problem
    v: np.ndarray
    layout: G.Layout
    offsets: np.ndarray          # exact signed lateral offsets of the data points (m, left +)
    stations: np.ndarray
    cov: np.ndarray              # covariance of the free parameters
    sigma0: float                # a-posteriori std of unit weight (m)
    success: bool
    nfev: int
    message: str

    @property
    def overlap_m(self):
        """Largest overlap of neighbouring elements (m), 0.0 if there is none."""
        return max([0.0] + [-v for v in self.layout.infeasibility])

    @property
    def alignment(self):
        return self.layout.alignment

    @property
    def curves(self):
        return self.problem.unpack(self.v)[1]

    @property
    def pis(self):
        return self.problem.unpack(self.v)[0]

    @property
    def full(self):
        return self.problem.full(self.v)

    @property
    def ssr(self):
        return float(np.sum(self.offsets ** 2))

    def _se_full(self):
        se = np.full(len(self.problem.full0), np.nan)
        se[self.problem.free] = np.sqrt(np.clip(np.diag(self.cov), 0, None))
        return se

    def radius_se(self):
        se, f = self._se_full(), self.full
        i0 = self.problem.i_logr
        return [math.exp(f[i0 + i]) * se[i0 + i] for i in range(self.problem.n_pi)]

    def spiral_se(self):
        se = self._se_full()
        return [[se[j] for j in idx] for idx in self.problem.i_ls]


def solve(problem, v0=None, sparse=True, max_nfev=300, dense_cov=True, rounds=4, tol=C.FIT_TOL):
    """Least squares with a finite-difference Jacobian. With sparse=True the Jacobian
    sparsity is derived from the current layout and refreshed for up to `rounds` rounds
    (curve extents move during the fit)."""
    v = problem.x0() if v0 is None else np.array(v0, float)
    lo, hi = problem.bounds()
    v = np.clip(v, lo, hi)
    nfev, res = 0, None
    for _ in range(rounds if sparse else 1):
        kw = {"jac_sparsity": problem.sparsity(v)} if sparse else {}
        res = least_squares(problem.residuals, v, bounds=(lo, hi), x_scale="jac", max_nfev=max_nfev,
                            xtol=tol, ftol=tol, gtol=tol, **kw)
        nfev += res.nfev
        moved = float(np.max(np.abs(res.x - v))) if len(v) else 0.0
        v = res.x
        if moved < 1e-7:
            break
    lay = problem.layout(v, clamp=True)
    sta, off = lay.alignment.project(problem.x, problem.y)
    m = len(problem.x)
    sigma0 = math.sqrt(float(np.sum(off ** 2)) / max(m - len(v), 1))
    if dense_cov:
        J = _dense_jacobian(problem, v, lo, hi)[:m]
    else:
        J = res.jac[:m].toarray() if hasattr(res.jac, "toarray") else np.asarray(res.jac)[:m]
    cov = sigma0 ** 2 * np.linalg.pinv(J.T @ J)
    feasible = all(val > -C.OVERLAP_TOL_M for val in lay.infeasibility)
    return FitResult(problem, v, lay, off, sta, cov, sigma0, bool(res.status > 0 and feasible), int(nfev), str(res.message))


def _dense_jacobian(problem, v, lo, hi, h=1e-6):
    f0 = problem.residuals(v)
    J = np.empty((len(f0), len(v)))
    for j in range(len(v)):
        step = h * max(1.0, abs(v[j]))
        vp = v.copy()
        if vp[j] + step > hi[j]:
            step = -step
        vp[j] += step
        J[:, j] = (problem.residuals(vp) - f0) / step
    return J


def make_problem(x, y, regions, data_step=C.FIT_DATA_STEP_M, names=None, sta_start=C.START_CHAINAGE_M,
                 ls0=C.LS_START_M, r_minor=C.R_MINOR_ASSUMED_M, spirals=SYM):
    """Problem with clothoid lengths of major curves = ls0 (free parameters, usually held) and
    minor-curve radii held at r_minor (or smaller where the curve must fit between neighbours)."""
    pis0, curves0 = initial_layout(x, y, regions)
    cs = []
    for c, r in zip(curves0, regions):
        if r.major:
            cs.append(G.Curve(c.radius, float(ls0), float(ls0)))
        else:
            cs.append(G.Curve(r_minor))
    pis = [tuple(p) for p in pis0]
    _make_feasible(pis, cs, regions)
    names = names or ["C%d" % (i + 1) for i in range(len(regions))]
    dx, dy = densify(np.asarray(x, float), np.asarray(y, float), data_step)
    modes = [spirals if r.major else ARC for r in regions]
    prob = Problem(dx, dy, pis, cs, modes, names, sta_start)
    for i, r in enumerate(regions):
        if not r.major:
            prob.fix(prob.i_logr + i, math.log(cs[i].radius))
    return prob


def hold_spirals(prob, lengths):
    """Hold the clothoid length parameters at lengths[i] (dict or list indexed by curve)."""
    for i, idx in enumerate(prob.i_ls):
        for j in idx:
            prob.fix(j, float(lengths[i]))


def _window(al, i, n, w):
    ts = [kp[1] for kp in al.keypoints if kp[0] in ("TS", "TC")]
    st = [kp[1] for kp in al.keypoints if kp[0] in ("ST", "CT")]
    a = al.sta_start if i - 1 < 0 else ts[i - 1]
    b = al.sta_end if i + 1 > n - 1 else st[i + 1]
    return a - w, b + w


def local_profile(base, i, vx, vy, grid=C.LS_GRID_M, window=C.PROFILE_WINDOW_M):
    """Sum of squared offsets near major curve i for each clothoid length on `grid`.

    PIs of curves i-1, i, i+1 and the radius of curve i are re-fitted for every length; all
    other parameters stay at `base`. Data: the fit's points (densified line) and the OSM
    vertices (vx, vy) between TS(i-1) - window and ST(i+1) + window."""
    prob = base.problem
    n = prob.n_pi
    a, b = _window(base.alignment, i, n, window)
    m = (base.stations >= a) & (base.stations <= b)
    vs, _ = base.alignment.project(vx, vy)
    mv = (vs >= a) & (vs <= b)
    loc = Problem(prob.x[m], prob.y[m], prob.pis0, prob.curves0, prob.modes, prob.names, prob.sta_start)
    rows = []
    for L in grid:
        loc.free[:] = False
        loc.fixed_values = base.full.copy()
        for j in prob.i_ls[i]:
            loc.fixed_values[j] = float(L)
        for k in (i - 1, i, i + 1):
            if 0 <= k < n:
                loc.free[2 * k] = loc.free[2 * k + 1] = True
        loc.free[prob.i_logr + i] = True
        res = solve(loc, sparse=False, dense_cov=False, max_nfev=C.PROFILE_MAX_NFEV)
        _, ov = res.alignment.project(vx[mv], vy[mv])
        rows.append({"curve": prob.names[i], "ls_m": float(L), "radius_m": res.curves[i].radius,
                     "ssr_line_m2": res.ssr, "n_line_points": int(m.sum()),
                     "ssr_vertices_m2": float(np.sum(ov ** 2)), "n_vertices": int(mv.sum()),
                     "overlap_mm": 1000.0 * res.overlap_m, "feasible": res.success})
    return rows


def _profile_job(args):
    base, i, vx, vy, grid = args
    return i, local_profile(base, i, vx, vy, grid)


def reconstruct(x, y, sigma=C.SEG_SIGMA_M, data_step=C.FIT_DATA_STEP_M, names=None,
                sta_start=C.START_CHAINAGE_M, r_minor=C.R_MINOR_ASSUMED_M, grid=C.LS_GRID_M,
                spirals_fixed=None, dense_cov=True, workers=1):
    """Three stages: (A) PIs + major radii with every clothoid held at LS_START_M; (B) for each
    major curve, the clothoid length minimising the local sum of squared vertex offsets on `grid`
    (skipped when spirals_fixed {curve index: length} is given); (C) PIs + radii re-fitted
    from the stage-A solution with the chosen lengths held. Returns (regions, FitResult, profiles)."""
    regions = detect(x, y, sigma=sigma)
    prob = make_problem(x, y, regions, data_step, names, sta_start, C.LS_START_M, r_minor)
    n = prob.n_pi
    hold_spirals(prob, [C.LS_START_M] * n)
    skel = solve(prob, dense_cov=False)
    profiles, chosen = {}, {i: 0.0 for i in range(n)}
    if spirals_fixed is not None:
        for i, r in enumerate(regions):
            if r.major:
                chosen[i] = float(spirals_fixed[i])
    else:
        xa, ya = np.asarray(x, float), np.asarray(y, float)
        jobs = [(skel, i, xa, ya, grid) for i, r in enumerate(regions) if r.major]
        if workers > 1 and len(jobs) > 1:
            with ProcessPoolExecutor(max_workers=workers) as ex:
                done = list(ex.map(_profile_job, jobs))
        else:
            done = [_profile_job(j) for j in jobs]
        for i, rows in done:
            ok = [rw for rw in rows if rw["feasible"]] or rows
            chosen[i] = min(ok, key=lambda rw: rw["ssr_vertices_m2"])["ls_m"]
            profiles[i] = rows
    prob.fixed_values = skel.full.copy()
    hold_spirals(prob, [chosen[i] for i in range(n)])
    final = solve(prob, dense_cov=dense_cov)
    if 0.0 < final.overlap_m < C.OVERLAP_TOL_M:
        for i, R in enumerate(close_overlaps(final.pis, final.curves, [r.major for r in regions])):
            if not regions[i].major:
                prob.fix(prob.i_logr + i, math.log(R))
        final.layout = prob.layout(final.v)
        final.stations, final.offsets = final.alignment.project(prob.x, prob.y)
    return regions, final, profiles


def close_overlaps(pis, curves, major):
    """Remove the small overlaps left by the soft penalty: the radius of an adjacent minor curve
    (an assumed value) is reduced just enough for its tangent length to fit. Returns new radii."""
    radii = [c.radius for c in curves]
    for _ in range(20):
        lay = G.build(pis, [G.Curve(R, c.ls_in, c.ls_out, c.name) for R, c in zip(radii, curves)], clamp=True)
        gaps = [(i, t) for i, t in enumerate(lay.tangent_lengths) if t < 0.0]
        if not gaps:
            break
        for i, t in gaps:
            near = [j for j in (i - 1, i) if 0 <= j < len(curves) and not major[j]]
            if near:
                j = max(near, key=lambda q: lay.curve_layouts[q].t_in)
                # plain arc: tangent length ~ radius; the 1e-10 m left is below build()'s minimum element length
                radii[j] *= 1.0 - (1e-10 - t) / lay.curve_layouts[j].t_in
    return radii


def refit_with_data(base, px, py, data_step=C.FIT_DATA_STEP_M, dense_cov=False, tol=C.MC_TOL):
    """Re-fit the baseline model (same curves, same held parameters) to other data points,
    e.g. noisy copies of the OSM vertices (Monte Carlo)."""
    prob = base.problem
    dx, dy = densify(np.asarray(px, float), np.asarray(py, float), data_step)
    p2 = Problem(dx, dy, prob.pis0, prob.curves0, prob.modes, prob.names, prob.sta_start)
    p2.free = prob.free.copy()
    p2.fixed_values = base.full.copy()
    return solve(p2, dense_cov=dense_cov, tol=tol)
