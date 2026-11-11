"""Static figures for the README, drawn only from committed inputs and results files.

Colours: categorical slots of a CVD-checked palette in fixed order (blue = circular arc,
orange = clothoid); tangents and text in neutral greys. Map data (c) OpenStreetMap
contributors (ODbL).
"""
import csv
import json
import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from . import config as C  # noqa: E402
from . import fit, landxml, osm  # noqa: E402

BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e4e3df"
SURFACE = "#fcfcfb"
EXPORT = "exports/ewl_tuas_link_pioneer_eb.xml"
ATTRIB = "Map data (c) OpenStreetMap contributors, ODbL. SVY21 / EPSG:3414. Desk study, not survey data."

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.facecolor": SURFACE, "figure.facecolor": "white",
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "svg.hashsalt": "railalign",
})


def _csv(rel):
    with open(C.ROOT / rel, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def _json(rel):
    return json.loads((C.ROOT / rel).read_text(encoding="utf-8"))


def _save(fig, name):
    out = C.ROOT / C.FIGURES / name
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130, metadata={"Software": None}, bbox_inches="tight")
    plt.close(fig)
    return out


def plan():
    al = landxml.read(C.ROOT / EXPORT)
    tr = osm.tracks()["eastbound"]
    curves = [r for r in _csv("results/curves.csv") if r["class"] == "major"]
    seg = _json("results/segment.json")
    fig, ax = plt.subplots(figsize=(12, 6.2))
    ax.plot(tr.x, tr.y, "-", color=MUTED, lw=0.6, zorder=1)
    ax.plot(tr.x, tr.y, "o", color=MUTED, ms=2.2, zorder=1, label="OSM vertices (track centreline)")
    seen = set()
    for e in al.elements:
        t = np.linspace(0, e.length, max(2, int(e.length / 2)))
        x, y = e.xy(t)
        col = {"line": INK2, "spiral": ORANGE, "arc": BLUE}[e.kind]
        lab = {"line": "tangent", "spiral": "clothoid transition", "arc": "circular arc"}[e.kind]
        ax.plot(x, y, "-", color=col, lw=2.0 if e.kind != "line" else 1.4, zorder=2,
                label=None if lab in seen else lab, solid_capstyle="round")
        seen.add(lab)
    for r in curves:
        sc = float(r["chainage_sc_m"] or r["chainage_ts_m"])
        cs = float(r["chainage_cs_m"] or r["chainage_st_m"])
        mx, my, th, k = al.at(0.5 * (sc + cs))
        nx, ny = -math.sin(th), math.cos(th)
        side = -1.0 if k > 0 else 1.0            # outside of the curve
        tx, ty = mx + side * 230 * nx, my + side * 230 * ny
        ax.annotate("%s  R %.0f m\n%.0f° %s" % (r["curve"], float(r["radius_m"]), float(r["deflection_deg"]), r["turn"]),
                    (mx, my), (tx, ty), fontsize=8, color=INK, ha="center", va="center",
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.6))
    for st in seg["stations"]:
        x, y, _, _ = al.at(min(max(st["chainage_m"], al.sta_start), al.sta_end))
        ax.plot(x, y, marker="s", color=INK, ms=4, zorder=3)
        ax.annotate(st["name"], (x, y), (6, -12), textcoords="offset points", fontsize=8, color=INK2)
    ax.plot([], [], "s", color=INK, ms=4, label="station (OSM node, projected)")
    xmin, xmax = ax.get_xlim()
    ymin, ymax = ax.get_ylim()
    ax.plot([xmin + 150, xmin + 650], [ymin + 120, ymin + 120], color=INK, lw=2)
    ax.text(xmin + 400, ymin + 170, "500 m", ha="center", fontsize=8, color=INK)
    ax.annotate("N", (xmax - 150, ymax - 120), (xmax - 150, ymax - 420), ha="center", fontsize=10, color=INK,
                arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.2))
    ax.set_aspect("equal")
    ax.set_xlabel("Easting (m, SVY21)")
    ax.set_ylabel("Northing (m, SVY21)")
    ax.set_title("EWL eastbound track, Tuas Link to Pioneer: reconstructed horizontal alignment", loc="left", color=INK)
    ax.legend(loc="lower right", fontsize=8)
    fig.text(0.01, 0.0, ATTRIB, fontsize=7, color=MUTED)
    return _save(fig, "plan.png")


def curvature():
    al = landxml.read(C.ROOT / EXPORT)
    tr = osm.tracks()["eastbound"]
    seg = _json("results/segment.json")
    offs = _csv("results/vertex_offsets.csv")
    summ = _json("results/fit_summary.json")
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(12, 6.4), sharex=True, gridspec_kw={"height_ratios": [3, 1.6]})
    styles = {15.0: (BLUE, ":"), 25.0: (ORANGE, "--"), 50.0: (AQUA, "-.")}
    for sg in C.SENS_SIGMAS_M:
        sm, _, k = fit.heading_profile(tr.x, tr.y, sigma=sg)
        col, ls = styles[sg]
        a1.plot(sm, k * 1000, ls, color=col, lw=1.0, label="OSM line, heading smoothed sigma %g m" % sg)
    smp = al.sample(1.0)
    a1.plot(smp["sta"] - al.sta_start, smp["k"] * 1000, "-", color=INK, lw=1.5, label="fitted alignment")
    for st in seg["stations"]:
        for ax in (a1, a2):
            ax.axvline(st["chainage_m"], color=MUTED, lw=0.6, zorder=0)
        a1.text(st["chainage_m"], 3.35, st["name"], rotation=90, fontsize=7, color=INK2, ha="right", va="top")
    a1.set_ylim(-3.6, 3.6)
    a1.set_ylabel("Curvature (1/km), + = left")
    a1.legend(loc="lower left", fontsize=7.5, ncol=2)
    a1.set_title("Curvature diagram: OSM line vs fitted tangents, clothoids and arcs", loc="left", color=INK)
    s = np.array([float(r["chainage_m"]) for r in offs])
    o = np.array([float(r["offset_m"]) for r in offs])
    a2.vlines(s, 0, o, color=BLUE, lw=1.0)
    a2.plot(s, o, "o", color=BLUE, ms=2.5, label="OSM vertex offset from fitted alignment")
    rms = summ["vertex_offset_rms_m"]
    for v in (rms, -rms):
        a2.axhline(v, color=INK2, lw=0.8, ls="--")
    a2.text(s.max(), rms, " RMS %.2f m" % rms, fontsize=7, color=INK2, va="bottom", ha="right")
    a2.set_ylabel("Offset (m), + = left")
    a2.set_xlabel("Chainage along the fitted alignment (m)")
    a2.legend(loc="lower left", fontsize=7.5)
    fig.text(0.01, -0.01, ATTRIB, fontsize=7, color=MUTED)
    return _save(fig, "curvature.png")


def speed():
    rows = [r for r in _csv("results/design_check.csv") if r["track_form"] == C.PRIMARY_TRACK_FORM]
    curves = {r["curve"]: r for r in _csv("results/curves.csv")}
    seg = _json("results/segment.json")
    lim = {r["limits"]: r for r in rows}
    fig, ax = plt.subplots(figsize=(12, 4.2))
    for level, col, word in (("desirable", BLUE, "Maximum"), ("absolute", ORANGE, "Absolute maximum")):
        lab = "radius-limited, %s cant %.0f + deficiency %.0f mm" % (
            word, float(lim[level]["cant_max_mm"]), float(lim[level]["deficiency_max_mm"]))
        first = True
        for r in rows:
            if r["limits"] != level:
                continue
            c = curves[r["curve"]]
            a, b = float(c["chainage_ts_m"]), float(c["chainage_st_m"])
            v = float(r["speed_radius_kmh"])
            ax.plot([a, b], [v, v], "-", color=col, lw=2.2, solid_capstyle="round", label=lab if first else None)
            m = 0.5 * (a + b)
            ax.plot([m, m], [float(r["speed_radius_mc_low_kmh"]), float(r["speed_radius_mc_high_kmh"])], "-", color=col, lw=0.8)
            if level == "desirable":
                ax.text(m, v - 7, "%s\n%.0f" % (r["curve"], v), ha="center", va="top", fontsize=7.5, color=INK)
                vt = float(r["speed_with_95_high_clothoid_kmh"])
                ax.plot(m, vt, "v", color=INK2, ms=5, label="with the longest clothoid the OSM data allow (desirable limits)" if first else None)
            first = False
    for st in seg["stations"]:
        ax.axvline(st["chainage_m"], color=MUTED, lw=0.6, zorder=0)
        ax.text(st["chainage_m"], 118, st["name"], rotation=90, fontsize=7, color=INK2, ha="right", va="top")
    ax.set_ylim(0, 120)
    ax.set_ylabel("Speed (km/h)")
    ax.set_xlabel("Chainage along the fitted alignment (m); plain line between curves not limited here")
    ax.set_title("Speed each curve would support under LTA CDC (A3) cant limits, concrete track assumed", loc="left", color=INK)
    ax.legend(loc="lower left", fontsize=7.5)
    fig.text(0.01, -0.03, "Vertical ticks: radius %g-%g %% Monte Carlo range. " % C.MC_PERCENTILES + ATTRIB, fontsize=7, color=MUTED)
    return _save(fig, "speed.png")


def transitions():
    prof = _csv("results/transition_profiles.csv")
    summ = _json("results/fit_summary.json")
    curves = {r["curve"]: r for r in _csv("results/curves.csv")}
    names = sorted({r["curve"] for r in prof}, key=lambda n: int(n[1:]))
    cols = 4
    rows_n = int(math.ceil(len(names) / cols))
    fig, axs = plt.subplots(rows_n, cols, figsize=(12, 2.6 * rows_n), sharex=True)
    thr = summ["profile_chi2_threshold_m2"]
    for ax, nm in zip(np.ravel(axs), names):
        rr = [r for r in prof if r["curve"] == nm]
        L = np.array([float(r["ls_m"]) for r in rr])
        ssr = np.array([float(r["ssr_vertices_m2"]) for r in rr])
        d = ssr - ssr.min()
        ax.plot(L, d, "-o", color=BLUE, ms=3, lw=1.2)
        ax.axhline(thr, color=INK2, lw=0.8, ls="--")
        ins = [float(r["ls_m"]) for r in rr if r["in_95_interval"] == "True"]
        ax.axvspan(min(ins), max(ins), color=BLUE, alpha=0.08, lw=0)
        ax.set_title("%s (R %.0f m)" % (nm, float(curves[nm]["radius_m"])), fontsize=8.5, loc="left", color=INK)
        ax.set_ylim(0, max(3 * thr, d.max() * 1.05))
    for ax in np.ravel(axs)[len(names):]:
        ax.set_visible(False)
    for ax in np.ravel(axs)[-cols:]:
        ax.set_xlabel("Clothoid length (m)")
    fig.suptitle("Local fit quality vs clothoid length: increase of vertex sum of squares (m²); dashed = %.0f %% threshold, "
                 "shaded = lengths the OSM data cannot reject" % (100 * C.PROFILE_CONFIDENCE), x=0.01, ha="left", fontsize=9, color=INK)
    fig.tight_layout()
    return _save(fig, "transitions.png")


def make_all():
    return [plan(), curvature(), speed(), transitions()]
