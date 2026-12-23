"""Offline pipeline: committed OSM snapshot -> results/, exports/, figures/.

    python scripts/run_all.py            # full run (~20 min: profiles + Monte Carlo)

Every number quoted in README.md is read from a file written here (see railalign/readme.py).
"""
import csv
import json
import math
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from . import __version__
from . import config as C
from . import design, exports, fit, landxml, osm
from . import geometry as G

ROOT = C.ROOT
CHI2_1_95 = 3.841458820694124      # chi-square quantile, 1 dof, at C.PROFILE_CONFIDENCE (checked in tests)


# ----------------------------------------------------------------------------- io helpers

def _clean(v, nd=4):
    if isinstance(v, dict):
        return {k: _clean(x, nd) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_clean(x, nd) for x in v]
    if isinstance(v, (np.floating, float)):
        v = float(v)
        if math.isnan(v) or math.isinf(v):
            return None
        return round(v, nd)
    if isinstance(v, np.integer):
        return int(v)
    if isinstance(v, np.bool_):
        return bool(v)
    return v


def write_json(rel, obj, nd=4):
    p = ROOT / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(_clean(obj, nd), indent=2) + "\n", encoding="utf-8", newline="\n")


def write_csv(rel, rows, nd=4):
    p = ROOT / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    rows = [_clean(r, nd) for r in rows]
    with open(p, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


# ----------------------------------------------------------------------------- inputs

def check_inputs():
    meta = json.loads((ROOT / C.RAW_OSM_META).read_text(encoding="utf-8"))
    sha = osm.sha256(ROOT / C.RAW_OSM)
    if sha != meta["sha256"]:
        raise RuntimeError("OSM snapshot does not match its recorded SHA-256")
    xmeta = json.loads((ROOT / C.XSD_META).read_text(encoding="utf-8"))
    xsha = osm.sha256(ROOT / C.XSD)
    if xsha != xmeta["sha256"]:
        raise RuntimeError("LandXML XSD does not match its recorded SHA-256")
    return meta, xmeta


def segment_info(tr, other, meta, doc):
    sp = np.diff(tr.s)
    tags, no_bridge = {}, 0
    for e in doc["elements"]:
        if e["type"] == "way" and e["id"] in tr.way_ids:
            no_bridge += "bridge" not in e.get("tags", {})
            for k in ("gauge", "bridge", "railway:preferred_direction", "electrified", "voltage"):
                if k in e.get("tags", {}):
                    tags.setdefault(k, set()).add(e["tags"][k])
    return {
        "line": "East West Line (OSM name tags)",
        "from_station": "Tuas Link (EW33)",
        "to": "%g m beyond Pioneer (EW28) station node" % C.END_EXTENSION_M,
        "track": tr.label,
        "track_note": "OSM railway:preferred_direction=forward along the chain from Tuas Link towards Pioneer",
        "way_ids": tr.way_ids,
        "vertices": len(tr.x),
        "length_m": tr.s[-1],
        "vertex_spacing_median_m": float(np.median(sp)),
        "vertex_spacing_max_m": float(np.max(sp)),
        "stations": [{"ref": ref, "name": v["name"], "chainage_m": v["chainage"], "offset_m": v["offset"]}
                     for ref, v in sorted(tr.stations.items(), key=lambda kv: kv[1]["chainage"])],
        "osm_tags_on_track_ways": {k: sorted(v) for k, v in tags.items()},
        "track_ways_without_bridge_tag": no_bridge,
        "other_track": {"label": other.label, "way_ids": other.way_ids, "vertices": len(other.x), "length_m": other.s[-1]},
        "osm_base_timestamp": meta["osm_base_timestamp"],
        "osm_sha256": meta["sha256"],
        "crs": C.CRS_TARGET,
    }


# ----------------------------------------------------------------------------- tables

def element_rows(al):
    rows = []
    for e in al.elements:
        x1, y1, th1 = e.end()
        k = e.k1 if e.kind == "spiral" and e.k1 != 0 else e.k0
        rows.append({
            "element": e.label, "type": e.kind,
            "chainage_start_m": round(e.sta0, 3), "chainage_end_m": round(e.sta1, 3), "length_m": round(e.length, 3),
            "radius_m": round(1.0 / abs(k), 3) if k else "inf",
            "turn": "left" if k > 0 else ("right" if k < 0 else ""),
            "start_easting_m": round(e.x0, 4), "start_northing_m": round(e.y0, 4),
            "end_easting_m": round(x1, 4), "end_northing_m": round(y1, 4),
            "bearing_start_deg": round(G.bearing_deg(e.theta0), 6), "bearing_end_deg": round(G.bearing_deg(th1), 6),
        })
    return rows


def keypoint_chainages(al):
    out = {}
    for kp in al.keypoints:
        if len(kp) > 4:
            out.setdefault(kp[4], {})[kp[0]] = kp[1]
    return out


def profile_interval(rows, s2):
    """Grid values whose vertex SSR is within chi2(1, 0.95) * s2 of the best one. Only rows
    whose local re-fit was accepted (overlaps within C.OVERLAP_TOL_M, solver converged) count."""
    grid = [r["ls_m"] for r in rows]
    rows = [r for r in rows if r.get("feasible", True)] or rows
    best = min(rows, key=lambda r: r["ssr_vertices_m2"])
    lim = best["ssr_vertices_m2"] + CHI2_1_95 * s2
    inside = [r["ls_m"] for r in rows if r["ssr_vertices_m2"] <= lim]
    return best["ls_m"], min(inside), max(inside), max(inside) >= max(grid)


# ----------------------------------------------------------------------------- Monte Carlo (worker)

def _mc_run(args):
    base, seed, sigma, x, y = args
    rng = np.random.default_rng(seed)
    nx = rng.normal(0.0, sigma, len(x))
    ny = rng.normal(0.0, sigma, len(y))
    res = fit.refit_with_data(base, x + nx, y + ny)
    return seed, [c.radius for c in res.curves], res.ssr, res.success, 1000.0 * res.overlap_m


def _variant_run(args):
    label, x, y, fixed, kw = args
    regs_v, res_v, _ = fit.reconstruct(x, y, spirals_fixed=fixed, dense_cov=False, **kw)
    _, vo_v = res_v.alignment.project(x, y)
    return label, curve_points(res_v, regs_v), len(regs_v), sum(r.major for r in regs_v), float(np.sqrt(np.mean(vo_v ** 2)))


def match_curves(ref, cand, max_dist=80.0):
    """ref/cand: lists of dict(name, x, y, sign). Returns {ref name: cand index or None}.
    One to one, nearest pairs first: a merged curve is not counted for two reference curves."""
    pairs = []
    for r in ref:
        for j, c in enumerate(cand):
            d = math.hypot(c["x"] - r["x"], c["y"] - r["y"])
            if c["sign"] == r["sign"] and d < max_dist:
                pairs.append((d, r["name"], j))
    out, used = {r["name"]: None for r in ref}, set()
    for _, name, j in sorted(pairs):
        if out[name] is None and j not in used:
            out[name] = j
            used.add(j)
    return out


def curve_points(res, regions):
    pis = res.pis
    out = []
    for i, (c, lay) in enumerate(zip(res.curves, res.layout.curve_layouts)):
        out.append({"name": c.name, "x": pis[i + 1][0], "y": pis[i + 1][1], "sign": 1 if lay.delta > 0 else -1,
                    "major": regions[i].major, "radius": c.radius, "ls": c.ls_in})
    return out


def spirals_by_position(regions_v, x, y, base_pts, base_ls, default=C.LS_START_M):
    """Clothoid lengths for a variant's major curves: that of the baseline curve with the
    nearest PI (same turn direction), else `default`."""
    s = fit.chainage(x, y)
    out = {}
    for i, r in enumerate(regions_v):
        if not r.major:
            out[i] = 0.0
            continue
        mid = 0.5 * (r.s_a + r.s_b)
        px, py = np.interp(mid, s, x), np.interp(mid, s, y)
        sign = 1 if r.delta > 0 else -1
        cands = [(math.hypot(b["x"] - px, b["y"] - py), b["name"]) for b in base_pts if b["major"] and b["sign"] == sign]
        cands.sort()
        out[i] = base_ls[cands[0][1]] if cands and cands[0][0] < 300.0 else default
    return out


# ----------------------------------------------------------------------------- main

def run(workers=3, mc_runs=C.MONTE_CARLO_RUNS, log=print):
    meta, xmeta = check_inputs()
    doc = osm.load()
    trs = osm.tracks(doc)
    tr, other = trs["eastbound"], trs["westbound"]
    crit = design.load_criteria()
    seg = segment_info(tr, other, meta, doc)
    write_json("results/segment.json", seg)

    # ---------------- baseline reconstruction
    log("baseline fit ...")
    regions, base, profiles = fit.reconstruct(tr.x, tr.y, workers=workers)
    al = base.alignment
    names = base.problem.names
    vs, vo = al.project(tr.x, tr.y)
    lx, ly = fit.densify(tr.x, tr.y, 1.0)
    _, lo_ = al.project(lx, ly)
    s2 = base.sigma0 ** 2          # residual variance: SSR / (vertices - fitted parameters)
    kpc = keypoint_chainages(al)
    pts = curve_points(base, regions)

    prof_rows, intervals = [], {}
    for i, rows in profiles.items():
        best, lo, hi, open_hi = profile_interval(rows, s2)
        ok = [r for r in rows if r["feasible"]] or rows
        thr = min(r["ssr_vertices_m2"] for r in ok) + CHI2_1_95 * s2
        rr = [r["radius_m"] for r in ok if r["ssr_vertices_m2"] <= thr]
        intervals[names[i]] = {"best_vertices": best, "low": lo, "high": hi, "open_high": open_hi,
                               "r_min": min(rr), "r_max": max(rr)}
        for r in rows:
            prof_rows.append({**r, "in_95_interval": bool(r["feasible"] and r["ssr_vertices_m2"] <= thr)})
    write_csv("results/transition_profiles.csv", prof_rows)

    rse = base.radius_se()
    curve_rows = []
    for i, (c, lay, reg) in enumerate(zip(base.curves, base.layout.curve_layouts, regions)):
        k = kpc.get(c.name, {})
        iv = intervals.get(c.name, {})
        curve_rows.append({
            "curve": c.name, "class": "major" if reg.major else "minor",
            "turn": "left" if lay.delta > 0 else "right", "deflection_deg": math.degrees(abs(lay.delta)),
            "radius_m": c.radius, "radius_source": "fitted" if reg.major else "assumed",
            "radius_se_jacobian_m": rse[i] if reg.major else None,
            "clothoid_m": c.ls_in, "clothoid_95_low_m": iv.get("low"), "clothoid_95_high_m": iv.get("high"),
            "clothoid_95_high_is_grid_end": iv.get("open_high"),
            "radius_over_clothoid_range_min_m": iv.get("r_min"), "radius_over_clothoid_range_max_m": iv.get("r_max"),
            "shift_m": design.shift(c.ls_in, c.radius) if c.ls_in > 0 else 0.0,
            "arc_length_m": lay.arc_length, "tangent_in_m": lay.t_in, "tangent_out_m": lay.t_out,
            "chainage_ts_m": k.get("TS", k.get("TC")), "chainage_sc_m": k.get("SC"), "chainage_cs_m": k.get("CS"),
            "chainage_st_m": k.get("ST", k.get("CT")),
            "pi_easting_m": base.pis[i + 1][0], "pi_northing_m": base.pis[i + 1][1],
        })

    # ---------------- Monte Carlo on the vertices
    sigma_mc = math.sqrt(s2)
    log("Monte Carlo %d runs (sigma %.3f m) ..." % (mc_runs, sigma_mc))
    jobs = [(base, C.MONTE_CARLO_SEED + k, sigma_mc, tr.x, tr.y) for k in range(mc_runs)]
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            mc = list(ex.map(_mc_run, jobs))
    else:
        mc = [_mc_run(j) for j in jobs]
    mc_rows = []
    for seed, radii, ssr, ok, overlap in mc:
        for nm, R, reg in zip(names, radii, regions):
            if reg.major:
                mc_rows.append({"seed": seed, "curve": nm, "radius_m": R, "ssr_m2": ssr, "overlap_mm": overlap, "converged": ok})
    write_csv("results/monte_carlo.csv", mc_rows)
    mc_stats = {}
    for nm, reg in zip(names, regions):
        if reg.major:
            arr = np.array([r["radius_m"] for r in mc_rows if r["curve"] == nm])
            mc_stats[nm] = {"p2_5": float(np.percentile(arr, C.MC_PERCENTILES[0])), "p97_5": float(np.percentile(arr, C.MC_PERCENTILES[1])),
                            "std": float(np.std(arr, ddof=1)), "runs": int(len(arr))}
    for row in curve_rows:
        st = mc_stats.get(row["curve"])
        row["radius_mc_p2_5_m"] = st["p2_5"] if st else None
        row["radius_mc_p97_5_m"] = st["p97_5"] if st else None
        row["radius_mc_sd_m"] = st["std"] if st else None
    write_csv("results/curves.csv", curve_rows)
    write_csv("results/elements.csv", element_rows(al))

    # ---------------- sensitivity variants (major radii)
    log("sensitivity variants ...")
    base_ls = {p["name"]: p["ls"] for p in pts}
    variants = []
    for sg in C.SENS_SIGMAS_M:
        if sg != C.SEG_SIGMA_M:
            variants.append(("segmentation sigma %g m" % sg, tr, dict(sigma=sg)))
    for st_ in C.SENS_RESAMPLE_M:
        if st_ != C.FIT_DATA_STEP_M:
            variants.append(("fit to OSM line densified to %g m" % st_, tr, dict(data_step=st_)))
    for rm in C.R_MINOR_SENSITIVITY_M:
        variants.append(("minor-curve radius assumed %g m" % rm, tr, dict(r_minor=rm)))
    variants.append(("other track (%s)" % other.label, other, {}))
    sens_rows = []
    vjobs = []
    for label, track, kw in variants:
        regs_v = fit.detect(track.x, track.y, sigma=kw.get("sigma", C.SEG_SIGMA_M))
        fixed = spirals_by_position(regs_v, track.x, track.y, pts, base_ls)
        vjobs.append((label, track.x, track.y, fixed, kw))
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            vres = list(ex.map(_variant_run, vjobs))
    else:
        vres = [_variant_run(j) for j in vjobs]
    for label, pts_v, n_curves, n_major, rms_v in vres:
        mp = match_curves([p for p in pts if p["major"]], pts_v)
        for p in pts:
            if not p["major"]:
                continue
            j = mp[p["name"]]
            sens_rows.append({"variant": label, "curve": p["name"], "matched": j is not None,
                              "radius_m": pts_v[j]["radius"] if j is not None else None,
                              "delta_radius_m": (pts_v[j]["radius"] - p["radius"]) if j is not None else None,
                              "curves_detected": n_curves, "major_curves_detected": n_major,
                              "vertex_rms_m": rms_v})
        log("  %s: %d curves" % (label, n_curves))
    # curvature-plateau radius (no fitting) for each smoothing choice
    for sg in C.SENS_SIGMAS_M:
        regs_p = fit.detect(tr.x, tr.y, sigma=sg)
        s = fit.chainage(tr.x, tr.y)
        cand = []
        for r in regs_p:
            mid = 0.5 * (r.s_a + r.s_b)
            cand.append({"name": "", "x": np.interp(mid, s, tr.x), "y": np.interp(mid, s, tr.y),
                         "sign": 1 if r.delta > 0 else -1, "radius": 1.0 / abs(r.k_plateau)})
        mp = match_curves([p for p in pts if p["major"]], cand, max_dist=250.0)
        for p in pts:
            if p["major"]:
                j = mp[p["name"]]
                sens_rows.append({"variant": "curvature plateau, sigma %g m (no fit)" % sg, "curve": p["name"], "matched": j is not None,
                                  "radius_m": cand[j]["radius"] if j is not None else None,
                                  "delta_radius_m": (cand[j]["radius"] - p["radius"]) if j is not None else None,
                                  "curves_detected": len(regs_p), "major_curves_detected": sum(r.major for r in regs_p),
                                  "vertex_rms_m": None})
    write_csv("results/sensitivity.csv", sens_rows)

    # ---------------- design check (major curves)
    log("design check ...")
    const = crit["equilibrium_cant"]["constant"]
    des_rows, cant_rows = [], []
    for row in curve_rows:
        if row["class"] != "major":
            continue
        R, nm = row["radius_m"], row["curve"]
        iv = intervals[nm]
        for form in C.TRACK_FORMS:
            for level in ("desirable", "absolute"):
                lim = design.limits(crit, form, level)
                v_r = design.speed_for_total_cant(R, lim.d_max + lim.i_max, const)
                l_req = design.transition_length_required(v_r, lim.d_max, lim.i_max, lim)
                mcs = mc_stats[nm]
                v_lo = design.speed_for_total_cant(mcs["p2_5"], lim.d_max + lim.i_max, const)
                v_hi = design.speed_for_total_cant(mcs["p97_5"], lim.d_max + lim.i_max, const)
                v_plo = design.speed_for_total_cant(iv["r_min"], lim.d_max + lim.i_max, const)
                v_phi = design.speed_for_total_cant(iv["r_max"], lim.d_max + lim.i_max, const)
                sp_best = design.permissible_speed(R, row["clothoid_m"], row["clothoid_m"], crit, form, level)
                sp_high = design.permissible_speed(R, iv["high"], iv["high"], crit, form, level)
                v_op = v_r - crit["operating_below_permissible_kmh"]["value"]
                el = crit["element_length"]
                des_rows.append({
                    "curve": nm, "track_form": form, "limits": level, "radius_m": R,
                    "radius_check": "ok" if R >= crit["radius_min_m"]["mainline_aboveground"]["minimum"] else
                    ("below minimum" if R >= crit["radius_min_m"]["mainline_aboveground"]["absolute_minimum"] else "below absolute minimum"),
                    "cant_max_mm": lim.d_max, "deficiency_max_mm": lim.i_max,
                    "speed_radius_kmh": v_r, "speed_radius_mc_low_kmh": v_lo, "speed_radius_mc_high_kmh": v_hi,
                    "speed_radius_clothoid_range_low_kmh": v_plo, "speed_radius_clothoid_range_high_kmh": v_phi,
                    "transition_needed_m": l_req,
                    "clothoid_fit_m": row["clothoid_m"], "clothoid_95_high_m": iv["high"],
                    "speed_with_fit_clothoid_kmh": sp_best.speed, "governing_fit_clothoid": sp_best.governing,
                    "speed_with_95_high_clothoid_kmh": sp_high.speed, "governing_95_high_clothoid": sp_high.governing,
                    "applied_cant_at_95_high_mm": sp_high.applied_cant,
                    "operating_speed_estimate_kmh": v_op,
                    "arc_length_m": row["arc_length_m"],
                    "arc_length_ok_minimum": row["arc_length_m"] >= max(el["minimum_factor"] * v_op, el["absolute_minimum_m"]),
                    "arc_length_ok_desirable": row["arc_length_m"] >= max(el["desirable_factor"] * v_op, el["absolute_minimum_m"]),
                })
        # cant table: applied cant ASSUMED at the concrete-track maximum
        D = crit["applied_cant_max_mm"][C.PRIMARY_TRACK_FORM]["maximum"]
        lim_d = design.limits(crit, C.PRIMARY_TRACK_FORM, "desirable")
        lim_a = design.limits(crit, C.PRIMARY_TRACK_FORM, "absolute")
        for V in C.SPEEDS_KMH:
            deq = design.round_half_up(design.equilibrium_cant(V, R, const))
            I = deq - D
            cant_rows.append({
                "curve": nm, "radius_m": R, "speed_kmh": V, "equilibrium_cant_mm": deq, "applied_cant_assumed_mm": D,
                "cant_deficiency_mm": max(I, 0), "cant_excess_mm": max(-I, 0),
                "lateral_acceleration_ms2": design.lateral_acceleration(max(I, 0), crit),
                "deficiency_within_maximum": I <= lim_d.i_max, "deficiency_within_absolute": I <= lim_a.i_max,
                "transition_needed_desirable_m": design.transition_length_required(V, D, I, lim_d),
                "transition_needed_minimum_m": design.transition_length_required(V, D, I, lim_a),
            })
    write_csv("results/design_check.csv", des_rows)
    write_csv("results/cant_table.csv", cant_rows)

    # ---------------- platforms straight? (cl. 2.2.1.9)
    plat_rows = platform_check(al, doc, tr, crit)
    write_csv("results/platform_check.csv", plat_rows)

    # ---------------- exports
    log("exports ...")
    exp = run_exports(al, tr, meta, xmeta, curve_rows, des_rows, crit)

    # ---------------- residuals & summary
    write_csv("results/vertex_offsets.csv", [{"vertex": i, "osm_node_id": nid, "chainage_m": s, "offset_m": o}
                                             for i, (nid, s, o) in enumerate(zip(tr.node_ids, vs, vo))])
    counts = {k: sum(1 for e in al.elements if e.kind == k) for k in ("line", "spiral", "arc")}
    fit_summary = {
        "curves": len(regions), "major_curves": sum(r.major for r in regions), "minor_curves": sum(not r.major for r in regions),
        "elements": len(al.elements), "elements_by_type": counts,
        "alignment_length_m": al.length,
        "vertex_offset_rms_m": float(np.sqrt(np.mean(vo ** 2))), "vertex_offset_max_m": float(np.max(np.abs(vo))),
        "vertex_offset_p95_m": float(np.percentile(np.abs(vo), C.RESIDUAL_PERCENTILE)),
        "line_offset_rms_m": float(np.sqrt(np.mean(lo_ ** 2))), "line_offset_max_m": float(np.max(np.abs(lo_))),
        "fit_points": len(base.problem.x), "free_parameters": int(base.problem.free.sum()),
        "sigma0_m": base.sigma0, "converged": base.success, "message": base.message,
        "monte_carlo_runs": mc_runs, "monte_carlo_sigma_m": sigma_mc,
        "monte_carlo_converged": int(sum(1 for m in mc if m[3])),
        "profile_chi2_threshold_m2": CHI2_1_95 * s2,
        "settings": {"seg_sigma_m": C.SEG_SIGMA_M, "seg_kappa_min_per_m": C.SEG_KAPPA_MIN,
                     "seg_deflection_min_deg": C.SEG_DEFLECTION_MIN_DEG, "major_deflection_deg": C.MAJOR_DEFLECTION_DEG,
                     "fit_data_step_m": C.FIT_DATA_STEP_M, "r_minor_assumed_m": C.R_MINOR_ASSUMED_M,
                     "overlap_tolerance_mm": 1000.0 * C.OVERLAP_TOL_M,
                     "ls_grid_m": list(C.LS_GRID_M), "ls_start_m": C.LS_START_M},
    }
    write_json("results/fit_summary.json", fit_summary)
    write_json("results/exports.json", exp)
    log("done")
    return fit_summary


def platform_check(al, doc, tr, crit, max_dist=30.0):
    clear = crit["platform_track_straight_clearance_m"]["value"]
    sts = osm.stations(doc)
    groups = {}
    for p in osm.platforms(doc):
        x, y = osm.to_svy21(p["lon"], p["lat"])
        s, off = al.project(x, y)
        if np.max(np.abs(off)) > max_dist:
            continue
        cx, cy = float(np.mean(x)), float(np.mean(y))
        ref = min(sts, key=lambda r: math.hypot(*(np.array(osm.to_svy21(sts[r]["lon"], sts[r]["lat"])) - [cx, cy])))
        g = groups.setdefault(ref, {"name": sts[ref]["name"], "ids": [], "a": np.inf, "b": -np.inf})
        g["ids"].append(p["osm_id"])
        g["a"], g["b"] = min(g["a"], float(s.min())), max(g["b"], float(s.max()))
    rows = []
    for ref, g in sorted(groups.items(), key=lambda kv: kv[1]["a"]):
        a, b = g["a"] - clear, g["b"] + clear
        curved = [e for e in al.elements if e.kind != "line" and e.sta1 > a and e.sta0 < b]
        before = [e.sta1 for e in al.elements if e.kind != "line" and e.sta1 <= g["a"]]
        after = [e.sta0 for e in al.elements if e.kind != "line" and e.sta0 >= g["b"]]
        rows.append({
            "station": "%s (%s)" % (g["name"], ref), "osm_platform_ways": " ".join(map(str, g["ids"])),
            "platform_start_m": g["a"], "platform_end_m": g["b"], "platform_length_m": g["b"] - g["a"],
            "gap_to_curve_before_m": (g["a"] - max(before)) if before else None,
            "gap_to_curve_after_m": (min(after) - g["b"]) if after else None,
            "curved_elements_within_clearance": " ".join(e.label for e in curved),
            "straight_with_clearance": not curved,
        })
    return rows


def run_exports(al, tr, meta, xmeta, curve_rows, des_rows, crit):
    out = {}
    base = "exports/ewl_tuas_link_pioneer_eb"
    desc = ("East West Line eastbound track, Tuas Link to beyond Pioneer, reconstructed from OpenStreetMap "
            "(ODbL, (c) OpenStreetMap contributors, snapshot %s). Desk study; not survey data; not an LTA alignment."
            % meta["osm_base_timestamp"])
    date, time_ = meta["osm_base_timestamp"][:10], meta["osm_base_timestamp"][11:19]
    xml = landxml.to_xml(al, "EWL-EB-TuasLink-Pioneer", desc, date, time_, __version__)
    xml_path = ROOT / (base + ".xml")
    xml_path.parent.mkdir(parents=True, exist_ok=True)
    xml_path.write_text(xml, encoding="utf-8", newline="\n")
    ok, errors = landxml.validate(xml_path, ROOT / C.XSD)
    back = landxml.read(xml_path)
    smp = al.sample(1.0)
    bx, by, _, _ = back.at_many(smp["sta"])
    out["landxml"] = {"file": base + ".xml", "schema": C.XSD, "schema_sha256": xmeta["sha256"], "valid": ok,
                      "errors": errors, "elements": len(al.elements),
                      "lines": sum(e.kind == "line" for e in al.elements), "spirals": sum(e.kind == "spiral" for e in al.elements),
                      "curves": sum(e.kind == "arc" for e in al.elements),
                      "readback_max_position_difference_mm": 1000.0 * float(np.max(np.hypot(bx - smp["x"], by - smp["y"]))),
                      "readback_length_difference_mm": 1000.0 * abs(back.length - al.length)}
    dxf_path = ROOT / (base + ".dxf")
    labels = {}
    for r in curve_rows:
        if r["class"] == "major":
            labels["%s R=%.0f" % (r["curve"], r["radius_m"])] = (r["pi_easting_m"] + 15.0, r["pi_northing_m"] + 15.0)
    exports.write_dxf(al, dxf_path, osm_xy=(tr.x, tr.y), labels=labels)
    d = exports.read_dxf(dxf_path)
    out["dxf"] = {"file": base + ".dxf", "lines": len(d["lines"]), "arcs": len(d["arcs"]), "spiral_polylines": len(d["spirals"]),
                  "insunits": d["units"]}
    rows = exports.setout_rows(al, C.SETOUT_STEP_M)
    exports.write_csv(rows, ROOT / (base + "_setout_20m.csv"))
    out["setout"] = {"file": base + "_setout_20m.csv", "rows": len(rows), "step_m": C.SETOUT_STEP_M}
    kp = keypoint_rows(al, curve_rows, des_rows)
    exports.write_csv(kp, ROOT / (base + "_keypoints.csv"))
    out["keypoints"] = {"file": base + "_keypoints.csv", "rows": len(kp)}
    out["dgn"] = dgn_export(xml_path, base)
    return out


def dgn_export(xml_path, base="exports/ewl_tuas_link_pioneer_eb"):
    """DGN v7 of the LandXML alignment (optional output; GDAL's DGN driver via pyogrio)."""
    dgn_path = ROOT / (base + ".dgn")
    try:
        dgn_path.unlink(missing_ok=True)      # the driver cannot append to an existing file
        al = landxml.read(xml_path)
        n = exports.write_dgn(al, dgn_path)
        back = exports.read_dgn(dgn_path) if n else None
        return {"file": base + ".dgn", "features": n, "features_read_back": len(back) if back else 0,
                "note": "written with GDAL's DGN (v7) driver via pyogrio and read back with it; not opened in any other software"}
    except Exception as exc:          # optional output
        return {"file": None, "error": repr(exc)}


def redo_dgn():
    """Re-write only the DGN export and its entry in results/exports.json."""
    rep = json.loads((ROOT / "results/exports.json").read_text(encoding="utf-8"))
    rep["dgn"] = dgn_export(ROOT / rep["landxml"]["file"])
    write_json("results/exports.json", rep)
    return rep["dgn"]


def keypoint_rows(al, curve_rows, des_rows):
    """Key points table with most of the fields listed in CDC cl. 2.2.5.2 (speeds and cant only for
    major curves; cant is the ASSUMED concrete-track maximum, not as-built)."""
    by_curve = {r["curve"]: r for r in curve_rows}
    speed = {(r["curve"]): r for r in des_rows if r["track_form"] == C.PRIMARY_TRACK_FORM and r["limits"] == "desirable"}
    rows = []
    for kp in al.keypoints:
        typ, sta, x, y = kp[:4]
        nm = kp[4] if len(kp) > 4 else ""
        i, t = al.locate(min(max(sta, al.sta_start), al.sta_end))
        e = al.elements[i]
        cr = by_curve.get(nm, {})
        sp = speed.get(nm, {})
        rows.append({
            "point": typ, "curve": nm, "chainage_m": round(sta, 3), "easting_m": round(x, 4), "northing_m": round(y, 4),
            "bearing_dms": G.dms(G.bearing_deg(e.heading(t)), 1),
            "radius_m": round(cr["radius_m"], 3) if cr else "", "radius_source": cr.get("radius_source", ""),
            "clothoid_m": round(cr["clothoid_m"], 1) if cr else "",
            "speed_by_radius_kmh": round(sp["speed_radius_kmh"], 1) if sp else "",
            "applied_cant_assumed_mm": sp.get("cant_max_mm", "") if sp else "",
        })
    return rows
