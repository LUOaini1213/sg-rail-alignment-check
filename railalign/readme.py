"""Render README.md from docs/README.template.md and the files in results/.

Placeholders (every number in the README must come through one of them):
  {{j:<file.json>:<dotted.path>[:<format>]}}       value from a JSON results file
  {{c:<file.csv>:<col>=<value>[,<col>=<value>]:<column>[:<format>]}}   one CSV cell
  {{n:<file.csv>[:<col>=<value>,...]}}             number of matching CSV rows
  {{table:<name>}}                                 a markdown table built below from results files
Only files under results/ (and exports.json written there) may be referenced.
"""
import csv
import json
import re

from . import config as C

TEMPLATE = "docs/README.template.md"
OUTPUT = "README.md"
PLACEHOLDER = re.compile(r"\{\{(.+?)\}\}")


def _load_json(rel):
    return json.loads((C.ROOT / rel).read_text(encoding="utf-8"))


def _load_csv(rel):
    with open(C.ROOT / rel, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def _check_file(rel):
    if not rel.startswith("results/"):
        raise ValueError("README values must come from results/: %s" % rel)


def _fmt(v, spec):
    if spec in (None, ""):
        return str(v)
    if spec == "int":
        return "{:,}".format(int(round(float(v))))
    if spec == "yesno":
        return "yes" if str(v) in ("True", "true", "1") or v is True else "no"
    try:
        return format(float(v), spec)
    except (TypeError, ValueError):
        return format(v, spec)


def _json_path(obj, path):
    for part in path.split("."):
        obj = obj[int(part)] if isinstance(obj, list) else obj[part]
    return obj


def _match(row, cond):
    if not cond:
        return True
    for c in cond.split(","):
        k, v = c.split("=", 1)
        if row.get(k) != v:
            return False
    return True


def resolve(expr):
    kind, _, rest = expr.partition(":")
    if kind == "j":
        parts = rest.split(":")
        _check_file(parts[0])
        return _fmt(_json_path(_load_json(parts[0]), parts[1]), parts[2] if len(parts) > 2 else None)
    if kind == "c":
        parts = rest.split(":")
        _check_file(parts[0])
        rows = [r for r in _load_csv(parts[0]) if _match(r, parts[1])]
        if len(rows) != 1:
            raise ValueError("%s selects %d rows" % (expr, len(rows)))
        return _fmt(rows[0][parts[2]], parts[3] if len(parts) > 3 else None)
    if kind == "n":
        parts = rest.split(":")
        _check_file(parts[0])
        return str(sum(1 for r in _load_csv(parts[0]) if _match(r, parts[1] if len(parts) > 1 else "")))
    if kind == "table":
        return TABLES[rest]()
    raise ValueError("unknown placeholder " + expr)


def render(text=None):
    text = text if text is not None else (C.ROOT / TEMPLATE).read_text(encoding="utf-8")
    return PLACEHOLDER.sub(lambda m: resolve(m.group(1).strip()), text)


def write():
    out = render()
    (C.ROOT / OUTPUT).write_text(out, encoding="utf-8", newline="\n")
    return out


# ----------------------------------------------------------------------------- tables

def _md(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(r) + " |" for r in rows]
    return "\n".join(out)


def _f(v, spec=".1f"):
    return "" if v in (None, "") else format(float(v), spec)


def table_curves():
    rows = []
    for r in _load_csv("results/curves.csv"):
        if r["class"] != "major":
            continue
        open_hi = "+" if r.get("clothoid_95_high_is_grid_end") == "True" else ""
        rows.append([r["curve"], r["turn"], _f(r["deflection_deg"]), _f(r["radius_m"]),
                     "%s - %s" % (_f(r["radius_mc_p2_5_m"]), _f(r["radius_mc_p97_5_m"])),
                     _f(r["clothoid_m"], ".0f"),
                     "%s - %s%s" % (_f(r["clothoid_95_low_m"], ".0f"), _f(r["clothoid_95_high_m"], ".0f"), open_hi),
                     "%s - %s" % (_f(r["radius_over_clothoid_range_min_m"], ".0f"), _f(r["radius_over_clothoid_range_max_m"], ".0f")),
                     _f(r["arc_length_m"]), _f(r["chainage_ts_m"], ".0f"), _f(r["chainage_st_m"], ".0f")])
    return _md(["Curve", "Turn", "Deflection (deg)", "Radius R (m)", "R, Monte Carlo %g-%g %% (m)" % C.MC_PERCENTILES,
                "Clothoid, best fit (m)", "Clothoid lengths not rejected (m)", "R over those lengths (m)",
                "Arc length (m)", "TS chainage (m)", "ST chainage (m)"], rows)


def table_minor():
    rr = [r for r in _load_csv("results/curves.csv") if r["class"] == "minor"]
    rows = [[r["curve"], r["turn"], _f(r["deflection_deg"], ".2f"), _f(r["radius_m"], ".0f"), _f(r["chainage_ts_m"], ".0f")] for r in rr]
    return _md(["Curve", "Turn", "Deflection (deg)", "Radius used (m, assumed)", "Chainage (m)"], rows)


def table_sensitivity():
    rows = _load_csv("results/sensitivity.csv")
    curves = [r["curve"] for r in _load_csv("results/curves.csv") if r["class"] == "major"]
    variants = []
    for r in rows:
        if r["variant"] not in variants:
            variants.append(r["variant"])
    out = []
    for v in variants:
        cells = [v]
        for c in curves:
            m = [r for r in rows if r["variant"] == v and r["curve"] == c]
            cells.append("n/m" if not m or m[0]["matched"] != "True" else "%+.1f" % float(m[0]["delta_radius_m"]))
        out.append(cells)
    return _md(["Variant (change in R vs baseline, m)"] + curves, out)


def table_design():
    rows = [r for r in _load_csv("results/design_check.csv") if r["track_form"] == C.PRIMARY_TRACK_FORM]
    out = []
    for r in rows:
        if r["limits"] != "desirable":
            continue
        a = [x for x in rows if x["curve"] == r["curve"] and x["limits"] == "absolute"][0]
        out.append([r["curve"], _f(r["radius_m"]), r["radius_check"],
                    "%s (%s - %s)" % (_f(r["speed_radius_kmh"]), _f(r["speed_radius_mc_low_kmh"]), _f(r["speed_radius_mc_high_kmh"])),
                    "%s - %s" % (_f(r["speed_radius_clothoid_range_low_kmh"]), _f(r["speed_radius_clothoid_range_high_kmh"])),
                    _f(a["speed_radius_kmh"]), _f(r["transition_needed_m"], ".0f"),
                    _f(r["clothoid_95_high_m"], ".0f") + ("+" if float(r["clothoid_95_high_m"]) >= max(C.LS_GRID_M) else ""),
                    _f(r["speed_with_95_high_clothoid_kmh"])])
    return _md(["Curve", "R (m)", "R vs CDC cl. 2.2.1.7", "Speed by radius, Maximum limits (km/h; Monte Carlo range)",
                "... over the R range of the plausible clothoids (km/h)", "Speed by radius, Absolute limits (km/h)",
                "Clothoid needed for the Maximum-limit speed (m)", "Longest clothoid OSM allows (m)",
                "Speed with that clothoid, Maximum limits (km/h)"], out)


def table_cant():
    rows = _load_csv("results/cant_table.csv")
    curves = []
    for r in rows:
        if r["curve"] not in curves:
            curves.append(r["curve"])
    speeds = []
    for r in rows:
        if r["speed_kmh"] not in speeds:
            speeds.append(r["speed_kmh"])
    out = []
    for c in curves:
        cells = [c]
        for v in speeds:
            r = [x for x in rows if x["curve"] == c and x["speed_kmh"] == v][0]
            d = int(float(r["cant_deficiency_mm"]))
            e = int(float(r["cant_excess_mm"]))
            flag = "" if r["deficiency_within_maximum"] == "True" else (" (>Max)" if r["deficiency_within_absolute"] == "True" else " (>Abs)")
            cells.append("%s / %s" % (r["equilibrium_cant_mm"], ("I %d%s" % (d, flag)) if d > 0 else "E %d" % e))
        out.append(cells)
    return _md(["Curve"] + ["%s km/h" % v for v in speeds], out)


def table_platforms():
    out = []
    for r in _load_csv("results/platform_check.csv"):
        out.append([r["station"], _f(r["platform_start_m"], ".0f"), _f(r["platform_end_m"], ".0f"),
                    _f(r["gap_to_curve_before_m"]), _f(r["gap_to_curve_after_m"]),
                    "yes" if r["straight_with_clearance"] == "True" else "no (%s)" % r["curved_elements_within_clearance"]])
    return _md(["Station", "Platform from (m)", "to (m)", "Gap to curve before (m)", "Gap to curve after (m)",
                "Straight incl. clearance"], out)


def table_mutation():
    rep = _load_json("results/mutation_report.json")
    first = {m["id"]: m for m in _load_json("results/mutation_report_round1.json")["mutants"]}
    out = []
    for m in rep["mutants"]:
        f = first.get(m["id"])
        caught = m["first_failure"].replace("FAILED ", "").replace("ERROR ", "").replace("tests/", "")
        out.append([m["id"], "`%s`" % m["file"].split("/")[-1], m["description"],
                    "-" if f is None else ("killed" if f["killed"] else "survived"),
                    "killed" if m["killed"] else "SURVIVED", "`%s`" % caught if m["killed"] and caught else ""])
    return _md(["#", "File", "Planted bug", "Round one", "Final", "First failing test"], out)


TABLES = {
    "curves": table_curves, "minor": table_minor, "sensitivity": table_sensitivity, "design": table_design,
    "cant": table_cant, "platforms": table_platforms, "mutation": table_mutation,
}
