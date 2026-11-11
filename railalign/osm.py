"""Read the committed Overpass snapshot, chain the East West Line running tracks and cut
the study segment. Projection: WGS84 (EPSG:4326) -> SVY21 / Singapore TM (EPSG:3414).

OpenStreetMap data (c) OpenStreetMap contributors, ODbL 1.0. OSM geometry is traced by
volunteers (mostly from aerial imagery); it is not survey data.
"""
import hashlib
import json
import math
import re
from dataclasses import dataclass, field

import numpy as np
from pyproj import Transformer

from . import config as C


@dataclass
class Track:
    label: str                      # e.g. "towards EW28 (eastbound)"
    way_ids: list
    node_ids: list
    x: np.ndarray                   # SVY21 easting (m)
    y: np.ndarray                   # SVY21 northing (m)
    lon: np.ndarray
    lat: np.ndarray
    stations: dict = field(default_factory=dict)   # ref -> dict(name, chainage, offset, x, y)

    @property
    def s(self):
        return np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(self.x), np.diff(self.y)))])


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def load(path=None):
    path = path or (C.ROOT / C.RAW_OSM)
    with open(path, "rb") as f:
        return json.loads(f.read().decode("utf-8"))


def transformer():
    return Transformer.from_crs(C.CRS_SOURCE, C.CRS_TARGET, always_xy=True)


def to_svy21(lon, lat):
    x, y = transformer().transform(np.asarray(lon, float), np.asarray(lat, float))
    return np.asarray(x), np.asarray(y)


def running_ways(doc):
    """Main-line East West Line ways (railway=subway, no service=* tag, matching name)."""
    pat = re.compile(C.LINE_NAME_REGEX)
    out = []
    for e in doc["elements"]:
        t = e.get("tags", {})
        if e["type"] == "way" and t.get("railway") == "subway" and "service" not in t and pat.search(t.get("name", "")):
            out.append(e)
    return out


def stations(doc):
    out = {}
    for e in doc["elements"]:
        t = e.get("tags", {})
        if e["type"] == "node" and t.get("railway") == "station" and t.get("station") == "subway" and t.get("ref", "").startswith("EW"):
            out[t["ref"]] = {"name": t.get("name", ""), "lon": e["lon"], "lat": e["lat"], "osm_id": e["id"]}
    return out


def platforms(doc):
    out = []
    for e in doc["elements"]:
        t = e.get("tags", {})
        if e["type"] == "way" and (t.get("railway") == "platform" or t.get("public_transport") == "platform"):
            out.append({"osm_id": e["id"], "ref": t.get("ref", ""),
                        "lon": [p["lon"] for p in e["geometry"]], "lat": [p["lat"] for p in e["geometry"]]})
    return out


def _chains(ways):
    """Chain ways that meet end-to-end at nodes shared by exactly two ways of the set."""
    ends = {}
    for w in ways:
        for nid in (w["nodes"][0], w["nodes"][-1]):
            ends.setdefault(nid, []).append(w["id"])
    byid = {w["id"]: w for w in ways}
    used, chains = set(), []
    for w in ways:
        if w["id"] in used:
            continue
        used.add(w["id"])
        seq = [(w["id"], False)]
        nodes = list(w["nodes"])
        coords = [(p["lon"], p["lat"]) for p in w["geometry"]]
        for forward in (True, False):
            while True:
                end = nodes[-1] if forward else nodes[0]
                nxt = [i for i in ends.get(end, []) if i not in used]
                if len(ends.get(end, [])) != 2 or len(nxt) != 1:
                    break
                v = byid[nxt[0]]
                used.add(v["id"])
                vn = list(v["nodes"])
                vc = [(p["lon"], p["lat"]) for p in v["geometry"]]
                rev = (vn[0] != end) if forward else (vn[-1] != end)
                if rev:
                    vn, vc = vn[::-1], vc[::-1]
                if forward:
                    nodes += vn[1:]
                    coords += vc[1:]
                    seq.append((v["id"], rev))
                else:
                    nodes = vn[:-1] + nodes
                    coords = vc[:-1] + coords
                    seq.insert(0, (v["id"], rev))
        chains.append({"ways": seq, "nodes": nodes, "coords": coords})
    return chains


def _project_point(px, py, x, y):
    """Chainage, signed offset (left +) and distance of a point on/near a polyline."""
    ax, ay, bx, by = x[:-1], y[:-1], x[1:], y[1:]
    dx, dy = bx - ax, by - ay
    L2 = dx * dx + dy * dy
    t = np.clip(((px - ax) * dx + (py - ay) * dy) / L2, 0.0, 1.0)
    qx, qy = ax + t * dx, ay + t * dy
    d = np.hypot(px - qx, py - qy)
    i = int(np.argmin(d))
    s = np.concatenate([[0.0], np.cumsum(np.sqrt(L2))])
    side = math.copysign(1.0, dx[i] * (py - ay[i]) - dy[i] * (px - ax[i]))
    return s[i] + t[i] * math.sqrt(L2[i]), side * d[i], d[i]


def _travel_direction(chain, byid):
    """+1 if OSM railway:preferred_direction says trains run in chain order, -1 if against,
    0 if only 'both' (bidirectional) or missing."""
    votes = 0
    for wid, rev in chain["ways"]:
        pd = byid[wid].get("tags", {}).get("railway:preferred_direction")
        if pd == "forward":
            votes += -1 if rev else 1
        elif pd == "backward":
            votes += 1 if rev else -1
    return int(np.sign(votes))


def tracks(doc=None):
    """Both running tracks from the start station, cut at END_STATION_REF + END_EXTENSION_M.

    Returns {label: Track}. Chains are oriented to start at START_STATION_REF.
    """
    doc = doc or load()
    ways = running_ways(doc)
    byid = {w["id"]: w for w in ways}
    sts = stations(doc)
    st_xy = {ref: to_svy21(v["lon"], v["lat"]) for ref, v in sts.items()}
    sx0, sy0 = st_xy[C.START_STATION_REF]
    out = {}
    for ch in _chains(ways):
        lon = np.array([c[0] for c in ch["coords"]])
        lat = np.array([c[1] for c in ch["coords"]])
        x, y = to_svy21(lon, lat)
        d_first, d_last = math.hypot(x[0] - sx0, y[0] - sy0), math.hypot(x[-1] - sx0, y[-1] - sy0)
        if min(d_first, d_last) > 200.0:
            continue                                  # not a chain that starts at the terminus
        flip = d_last < d_first
        if flip:
            x, y, lon, lat = x[::-1], y[::-1], lon[::-1], lat[::-1]
            ch = {"ways": [(w, not r) for w, r in ch["ways"][::-1]], "nodes": ch["nodes"][::-1], "coords": ch["coords"][::-1]}
        direction = _travel_direction(ch, byid)
        s_end_station, _, d_end = _project_point(*st_xy[C.END_STATION_REF], x, y)
        if d_end > C.STATION_SNAP_MAX_M:
            continue
        s = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(x), np.diff(y)))])
        cut = s_end_station + C.END_EXTENSION_M
        last = int(np.searchsorted(s, cut))           # first vertex at or beyond the cut chainage
        if last >= len(s):
            raise ValueError("track chain ends before the requested segment end")
        k = slice(0, last + 1)
        label = {1: "eastbound", -1: "westbound", 0: "bidirectional"}[direction]
        tr = Track(label, [w for w, _ in ch["ways"]], ch["nodes"][k], x[k], y[k], lon[k], lat[k])
        for ref, (px, py) in st_xy.items():
            sc, off, dist = _project_point(px, py, tr.x, tr.y)
            if dist <= C.STATION_SNAP_MAX_M and 0.0 < sc < tr.s[-1]:
                tr.stations[ref] = {"name": sts[ref]["name"], "chainage": sc, "offset": off, "x": float(px), "y": float(py)}
        out[label] = tr
    return out
