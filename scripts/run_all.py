"""Run the whole offline pipeline: committed inputs -> results/, exports/, figures/, README.md.

    python scripts/run_all.py [--workers 3] [--mc-runs 30]

Needs no network. Takes roughly 20 minutes (transition-length profiles and Monte Carlo).
"""
import argparse
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from railalign import config as C  # noqa: E402
from railalign import pipeline  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--mc-runs", type=int, default=C.MONTE_CARLO_RUNS)
    ap.add_argument("--skip-fit", action="store_true", help="only redraw figures and README from results/")
    ap.add_argument("--fit-only", action="store_true", help="only write results/ and exports/")
    ap.add_argument("--dgn-only", action="store_true", help="only re-write the DGN export from the LandXML export")
    args = ap.parse_args()
    t0 = time.time()
    if args.dgn_only:
        print(pipeline.redo_dgn())
        from railalign import summary
        summary.write()
        return
    if not args.skip_fit:
        pipeline.run(workers=args.workers, mc_runs=args.mc_runs,
                     log=lambda m: print("[%6.0fs] %s" % (time.time() - t0, m), flush=True))
    from railalign import summary
    summary.write()
    if not args.fit_only:
        from railalign import figures, readme
        figures.make_all()
        readme.write()
    print("finished in %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
