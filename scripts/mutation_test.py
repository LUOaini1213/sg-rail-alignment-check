"""Mutation test of the test suite: does each deliberate bug make the tests fail?

    python scripts/mutation_test.py [--workers 3] [--only M01,M02] [--report results/mutation_report.json]

Copies the repository (without .git/.venv) to temporary directories, checks that the
unmodified suite passes there, then for every mutant: replaces one exact snippet (which
must occur exactly once), byte-compiles the file, runs pytest (-x, slow tests deselected)
and records whether the suite failed ("killed"). The copies are deleted afterwards.
"""
import argparse
import json
import py_compile
import queue
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
# The README quotes this script's own report, so the README-render test is left out here;
# the slow full re-fit is left out to keep one run under a minute.
DESELECT = ["--deselect", "tests/test_readme.py::test_readme_is_the_rendered_template"]
PYTEST = [sys.executable, "-m", "pytest", "-x", "-q", "-m", "not slow", "-p", "no:cacheprovider"] + DESELECT

# (id, file, original snippet, mutated snippet, description)
MUTANTS = [
    ("M01", "railalign/geometry.py", "th = self.theta0 + self.k0 * u + 0.5 * self.dk * u * u",
     "th = self.theta0 + self.k0 * u + self.dk * u * u", "clothoid heading integrated with the wrong quadratic term"),
    ("M02", "railalign/geometry.py", "self.y0 - (np.cos(th) - math.cos(self.theta0)) / k)",
     "self.y0 + (np.cos(th) - math.cos(self.theta0)) / k)", "arc closed form: wrong sign of the northing term"),
    ("M03", "railalign/geometry.py", "t_in = k1 + (R + p2) / math.sin(ad) - (R + p1) / math.tan(ad)",
     "t_in = k1 + (R + p1) / math.sin(ad) - (R + p2) / math.tan(ad)", "unequal transitions: shifts swapped in the entry tangent length"),
    ("M04", "railalign/geometry.py", "return Y - radius * (1.0 - math.cos(th)), X - radius * math.sin(th)",
     "return Y - radius * (1.0 - math.cos(th)), X - radius * th", "abscissa k of the shifted tangent point approximated"),
    ("M05", "railalign/geometry.py", "arc = R * (ad - c.ls_in / (2.0 * R) - c.ls_out / (2.0 * R))",
     "arc = R * (ad - c.ls_in / R - c.ls_out / (2.0 * R))", "circular arc length: entry clothoid angle doubled"),
    ("M06", "railalign/geometry.py", "return (90.0 - math.degrees(theta)) % 360.0",
     "return (math.degrees(theta) - 90.0) % 360.0", "bearing measured anticlockwise"),
    ("M07", "railalign/geometry.py", "s = np.clip(s + g / (1.0 - k * d), self.sta_start, self.sta_end)",
     "s = np.clip(s + g / (1.0 + k * d), self.sta_start, self.sta_end)", "projection Newton step with the wrong derivative"),
    ("M08", "railalign/geometry.py", "x = pis[i + 1][0] - lay.t_in * math.cos(lay.theta_in)",
     "x = pis[i + 1][0] + lay.t_in * math.cos(lay.theta_in)", "TS placed on the wrong side of the PI"),
    ("M09", "railalign/fit.py", "delta = float(ths[b] - ths[a])",
     "delta = float(ths[a] - ths[b])", "segmentation: deflection sign flipped"),
    ("M10", "railalign/fit.py", 'chosen[i] = min(ok, key=lambda rw: rw["ssr_vertices_m2"])["ls_m"]',
     'chosen[i] = max(ok, key=lambda rw: rw["ssr_vertices_m2"])["ls_m"]', "profile picks the worst clothoid length"),
    ("M11", "railalign/geometry.py", "return s, -(px - x) * np.sin(th) + (py - y) * np.cos(th)",
     "return s, (px - x) * np.sin(th) - (py - y) * np.cos(th)", "lateral offset sign flipped (right = +)"),
    ("M12", "railalign/fit.py", "n = max(1, int(math.ceil(L / max_step)))",
     "n = max(1, int(L // max_step))", "densify leaves gaps longer than the step"),
    ("M13", "railalign/design.py", "return const * V * V / R",
     "return const * V / R", "equilibrium cant linear in speed"),
    ("M14", "railalign/design.py", "return int(5 * math.ceil(x / 5.0 - 1e-12))",
     "return int(5 * round(x / 5.0))", "applied cant rounded to nearest 5 mm instead of up"),
    ("M15", "railalign/design.py", 'return I * f["g_ms2"] / f["track_centres_mm"]',
     'return I * f["g_ms2"] / 1435.0', "lateral acceleration divided by the gauge, not the 1500 mm track centres"),
    ("M16", "railalign/design.py", "V * I / (lim.rate_i * 3.6), lim.lt_abs_min)",
     "V * I / (lim.rate_d * 3.6), lim.lt_abs_min)", "deficiency-rate term uses the cant-rate limit"),
    ("M17", "railalign/design.py", "v_hi = speed_for_total_cant(R, D + lim.i_max, const)",
     "v_hi = speed_for_total_cant(R, lim.d_max + lim.i_max, const)", "speed bound ignores the cant actually applied"),
    ("M18", "railalign/design.py", "if min(lengths) < lim.lt_abs_min:",
     "if max(lengths) < lim.lt_abs_min:", "a curve with one short transition still treated as transitioned"),
    ("M19", "railalign/design.py",
     'return Limits(level, cant["absolute_maximum"], dfc["absolute_maximum"], rd["absolute_maximum"], ri["absolute_maximum"],',
     'return Limits(level, cant["maximum"], dfc["absolute_maximum"], rd["absolute_maximum"], ri["absolute_maximum"],',
     "absolute limit set uses the Maximum applied cant"),
    ("M20", "railalign/landxml.py", 'return "%.6f %.6f" % (y, x)            # LandXML order: northing easting',
     'return "%.6f %.6f" % (x, y)            # LandXML order: northing easting', "LandXML points written easting northing"),
    ("M21", "railalign/landxml.py", 'rot = "ccw" if k > 0 else "cw"\n            out.append(\'        <Curve',
     'rot = "cw" if k > 0 else "ccw"\n            out.append(\'        <Curve', "LandXML Curve rotation inverted"),
    ("M22", "railalign/landxml.py", 'lab, _f(e.length), "INF" if entry else _f(R), _f(R) if entry else "INF", rot, _f(e.sta0),',
     'lab, _f(e.length), _f(R) if entry else "INF", "INF" if entry else _f(R), rot, _f(e.sta0),', "Spiral radiusStart/radiusEnd swapped"),
    ("M23", "railalign/landxml.py", "th = a0 + sgn * math.pi / 2",
     "th = a0 - sgn * math.pi / 2", "reader: arc start heading reversed"),
    ("M24", "railalign/exports.py", "    if k < 0:\n        a0, a1 = a1, a0",
     "    if k > 0:\n        a0, a1 = a1, a0", "DXF arc angles swapped for the wrong turn direction"),
    ("M25", "railalign/exports.py", '"bearing_deg": round(b, 6),',
     '"bearing_deg": round(math.degrees(th), 6),', "set-out table: maths angle instead of bearing"),
    ("M26", "railalign/readme.py", '    if not rel.startswith("results/"):',
     '    if False:', "README values allowed from any file"),
    ("M27", "railalign/pipeline.py", 'lim = best["ssr_vertices_m2"] + CHI2_1_95 * s2',
     'lim = best["ssr_vertices_m2"] + 2.0 * CHI2_1_95 * s2', "profile interval threshold doubled"),
    ("M28", "railalign/pipeline.py", "if c[\"sign\"] == r[\"sign\"] and d < max_dist:",
     "if d < max_dist:", "curve matching ignores the turn direction"),
    ("M29", "railalign/osm.py", "votes += -1 if rev else 1\n        elif pd",
     "votes += 1 if rev else -1\n        elif pd", "direction of travel read backwards (tracks swapped)"),
    ("M30", "railalign/osm.py", "cut = s_end_station + C.END_EXTENSION_M",
     "cut = s_end_station", "segment cut at the last station instead of beyond it"),
]

SKIP_DIRS = {".git", ".venv", "__pycache__", ".pytest_cache", ".mutation_tmp"}


def copy_repo(dst, skip_files=()):
    def ignore(d, names):
        return [n for n in names if n in SKIP_DIRS or n in skip_files]
    shutil.copytree(ROOT, dst, ignore=ignore)


def run_tests(cwd):
    t0 = time.time()
    p = subprocess.run(PYTEST, cwd=cwd, capture_output=True, text=True)
    return p.returncode, time.time() - t0, (p.stdout + p.stderr)[-1500:]


def count_tests(cwd):
    def n(extra):
        p = subprocess.run([sys.executable, "-m", "pytest", "--collect-only", "-q", "-p", "no:cacheprovider"] + extra,
                           cwd=cwd, capture_output=True, text=True)
        return sum(1 for line in p.stdout.splitlines() if "::" in line)
    return n([]), n(["-m", "not slow"] + DESELECT)


def run_mutant(work, mutant):
    mid, rel, old, new, desc = mutant
    f = work / rel
    src = f.read_text(encoding="utf-8")
    n = src.count(old)
    if n != 1:
        raise SystemExit("%s: original snippet found %d times in %s" % (mid, n, rel))
    f.write_text(src.replace(old, new), encoding="utf-8", newline="\n")
    try:
        try:
            py_compile.compile(str(f), doraise=True)
            compiled = True
        except py_compile.PyCompileError:
            compiled = False
        code, secs, out = run_tests(work) if compiled else (None, 0.0, "")
    finally:
        f.write_text(src, encoding="utf-8", newline="\n")
    killed = bool(compiled and code != 0)
    first_fail = next((line for line in out.splitlines() if line.startswith("FAILED") or line.startswith("ERROR")), "")
    print("%s %-8s %5.0fs %s" % (mid, "killed" if killed else "SURVIVED", secs, desc), flush=True)
    # keep the test id only (assertion text can contain temporary paths)
    return {"id": mid, "file": rel, "description": desc, "compiled": compiled, "killed": killed,
            "seconds": round(secs, 1), "first_failure": first_fail.split(" - ")[0][:200]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="", help="comma-separated mutant ids")
    ap.add_argument("--round", type=int, default=2)
    ap.add_argument("--report", default="results/mutation_report.json")
    ap.add_argument("--workers", type=int, default=3, help="mutants tested in parallel, each in its own copy")
    ap.add_argument("--without", default="", help="comma-separated test files to leave out of the copy "
                                                  "(used to reproduce an earlier state of the suite)")
    args = ap.parse_args()
    only = set(filter(None, args.only.split(",")))
    skip = tuple(filter(None, args.without.split(",")))
    todo = [m for m in MUTANTS if not only or m[0] in only]
    tmp = Path(tempfile.mkdtemp(prefix="railalign_mut_"))
    try:
        copies = []
        for k in range(max(1, min(args.workers, len(todo)))):
            copy_repo(tmp / ("repo%d" % k), skip)
            copies.append(tmp / ("repo%d" % k))
        total, fast = count_tests(copies[0])
        code, secs, out = run_tests(copies[0])
        if code != 0:
            print(out)
            raise SystemExit("unmodified suite fails in the copy - fix that first")
        print("baseline: %d tests collected, %d run per mutant, pass in %.0f s" % (total, fast, secs), flush=True)
        free = queue.Queue()
        for c in copies:
            free.put(c)

        def job(m):
            work = free.get()
            try:
                return run_mutant(work, m)
            finally:
                free.put(work)

        with ThreadPoolExecutor(max_workers=len(copies)) as ex:
            results = list(ex.map(job, todo))
        rep = {"round": args.round, "tests_collected": total, "tests_run_per_mutant": fast,
               "test_files_left_out": list(skip),
               "selection": "pytest -x -m 'not slow' --deselect tests/test_readme.py::test_readme_is_the_rendered_template",
               "baseline_passed": True,
               "mutants_total": len(results), "mutants_killed": sum(r["killed"] for r in results),
               "mutants_not_compiling": sum(not r["compiled"] for r in results),
               "survivors": [r["id"] for r in results if not r["killed"]],
               "survivors_text": ", ".join(r["id"] for r in results if not r["killed"]) or "none", "mutants": results}
        out_path = ROOT / args.report
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(rep, indent=2) + "\n", encoding="utf-8", newline="\n")
        print("killed %d / %d" % (rep["mutants_killed"], rep["mutants_total"]))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
