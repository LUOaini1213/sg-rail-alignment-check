"""Download the OpenStreetMap snapshot used by the study (needs network; NOT run by tests or CI).

    python scripts/fetch_osm.py --out-dir <empty directory>

Writes the Overpass response byte-for-byte to <out-dir>/osm_ewl_tuas.json and a metadata
file (query, endpoint, OSM base timestamp, retrieval time, SHA-256). Review the files,
then copy both into data/raw/. The committed snapshot is the input of every result;
re-running this script later returns newer OSM data and therefore different numbers.
"""
import argparse
import datetime as dt
import hashlib
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from railalign import config as C  # noqa: E402

USER_AGENT = "sg-rail-alignment-check/0.1 (personal desk study; github.com/LUOaini1213)"


def fetch(query, endpoint, attempts=5):
    body = urllib.parse.urlencode({"data": query}).encode("utf-8")
    wait = 20.0
    for i in range(attempts):
        req = urllib.request.Request(endpoint, data=body, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=180) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code not in (429, 504) or i == attempts - 1:
                raise
            print("HTTP %d, retrying in %.0f s" % (e.code, wait), file=sys.stderr)
            time.sleep(wait)
            wait *= 2
    raise RuntimeError("unreachable")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    retrieved = dt.datetime.now(dt.timezone.utc).replace(microsecond=0)
    raw = fetch(C.OVERPASS_QUERY, C.OVERPASS_ENDPOINT)
    doc = json.loads(raw.decode("utf-8"))
    name = Path(C.RAW_OSM).name
    (out / name).write_bytes(raw)
    meta = {
        "file": C.RAW_OSM,
        "sha256": hashlib.sha256(raw).hexdigest(),
        "bytes": len(raw),
        "endpoint": C.OVERPASS_ENDPOINT,
        "query": C.OVERPASS_QUERY,
        "osm_base_timestamp": doc["osm3s"]["timestamp_osm_base"],
        "retrieved_utc": retrieved.isoformat().replace("+00:00", "Z"),
        "generator": doc.get("generator"),
        "elements": len(doc["elements"]),
        "licence": "ODbL 1.0 - (c) OpenStreetMap contributors - https://www.openstreetmap.org/copyright",
    }
    (out / Path(C.RAW_OSM_META).name).write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
