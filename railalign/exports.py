"""DXF (ezdxf), setting-out table and optional DGN v7 (GDAL/OGR through pyogrio) exports."""
import csv
import math
import struct

import ezdxf
import numpy as np

from . import geometry as G

LAYERS = {
    "OSM_TRACK": 8,        # source polyline (grey)
    "ALIGN_TANGENT": 3,
    "ALIGN_SPIRAL": 1,
    "ALIGN_CURVE": 5,
    "KEYPOINT": 2,
    "CHAINAGE": 7,
    "LABEL": 7,
}
SPIRAL_STEP_M = 1.0


def _arc_angles(e):
    """DXF arcs run anticlockwise: (centre, radius, start_deg, end_deg)."""
    k = e.k0
    cx, cy = e.x0 - math.sin(e.theta0) / k, e.y0 + math.cos(e.theta0) / k
    x1, y1, _ = e.end()
    a0 = math.degrees(math.atan2(e.y0 - cy, e.x0 - cx)) % 360.0
    a1 = math.degrees(math.atan2(y1 - cy, x1 - cx)) % 360.0
    if k < 0:
        a0, a1 = a1, a0
    return (cx, cy), 1.0 / abs(k), a0, a1


def write_dxf(al, path, osm_xy=None, tick_step=100.0, labels=None):
    doc = ezdxf.new("R2013", setup=False)
    doc.header["$INSUNITS"] = 6           # metres
    doc.header["$MEASUREMENT"] = 1
    for name, color in LAYERS.items():
        doc.layers.add(name, color=color)
    msp = doc.modelspace()
    if osm_xy is not None:
        msp.add_lwpolyline(list(zip(*osm_xy)), dxfattribs={"layer": "OSM_TRACK"})
    for e in al.elements:
        if e.kind == "line":
            x1, y1, _ = e.end()
            msp.add_line((e.x0, e.y0), (x1, y1), dxfattribs={"layer": "ALIGN_TANGENT"})
        elif e.kind == "arc":
            c, r, a0, a1 = _arc_angles(e)
            msp.add_arc(c, r, a0, a1, dxfattribs={"layer": "ALIGN_CURVE"})
        else:
            n = max(2, int(math.ceil(e.length / SPIRAL_STEP_M)))
            t = np.linspace(0.0, e.length, n + 1)
            x, y = e.xy(t)
            msp.add_lwpolyline(list(zip(x, y)), dxfattribs={"layer": "ALIGN_SPIRAL"})
    for kp in al.keypoints:
        typ, sta, x, y = kp[:4]
        msp.add_point((x, y), dxfattribs={"layer": "KEYPOINT"})
        txt = "%s %s CH %.3f" % (typ, kp[4] if len(kp) > 4 else "", sta)
        msp.add_text(txt, height=2.0, dxfattribs={"layer": "KEYPOINT"}).set_placement((x + 3.0, y + 3.0))
    s = math.ceil(al.sta_start / tick_step) * tick_step
    while s <= al.sta_end + 1e-9:
        x, y, th, _ = al.at(s)
        nx, ny = -math.sin(th), math.cos(th)
        msp.add_line((x - 3 * nx, y - 3 * ny), (x + 3 * nx, y + 3 * ny), dxfattribs={"layer": "CHAINAGE"})
        msp.add_text("%.0f" % s, height=3.0, dxfattribs={"layer": "CHAINAGE"}).set_placement((x + 5 * nx, y + 5 * ny))
        s += tick_step
    for text, (x, y) in (labels or {}).items():
        msp.add_text(text, height=6.0, dxfattribs={"layer": "LABEL"}).set_placement((x, y))
    doc.saveas(str(path))


def read_dxf(path):
    """Entities of the alignment layers, for the round-trip test."""
    doc = ezdxf.readfile(str(path))
    msp = doc.modelspace()
    out = {"lines": [], "arcs": [], "spirals": [], "units": doc.header.get("$INSUNITS")}
    for e in msp.query("LINE[layer=='ALIGN_TANGENT']"):
        out["lines"].append(((e.dxf.start.x, e.dxf.start.y), (e.dxf.end.x, e.dxf.end.y)))
    for e in msp.query("ARC[layer=='ALIGN_CURVE']"):
        out["arcs"].append(((e.dxf.center.x, e.dxf.center.y), e.dxf.radius, e.dxf.start_angle, e.dxf.end_angle))
    for e in msp.query("LWPOLYLINE[layer=='ALIGN_SPIRAL']"):
        out["spirals"].append([(p[0], p[1]) for p in e.get_points("xy")])
    return out


def setout_rows(al, step, crit_decimals=(3, 4)):
    """Chainage, SVY21 coordinates and bearing every `step` metres plus the end point."""
    dc, dx = crit_decimals
    s0 = math.ceil(al.sta_start / step - 1e-9) * step
    stations = list(np.arange(s0, al.sta_end + 1e-9, step))
    if stations[-1] < al.sta_end - 1e-6:
        stations.append(al.sta_end)
    rows = []
    for s in stations:
        i, t = al.locate(s)
        e = al.elements[i]
        x, y = e.xy(t)
        th, k = e.heading(t), e.curvature(t)
        b = G.bearing_deg(th)
        rows.append({
            "chainage_m": round(float(s), dc),
            "easting_m": round(float(x), dx),
            "northing_m": round(float(y), dx),
            "bearing_deg": round(b, 6),
            "bearing_dms": G.dms(b, 1),
            "element": e.label,
            "element_type": e.kind,
            "curvature_1_per_km": round(k * 1000.0, 4),
            "radius_m": ("%.3f" % (1.0 / abs(k))) if abs(k) > 1e-12 else "inf",
            "turn": "left" if k > 1e-12 else ("right" if k < -1e-12 else ""),
        })
    return rows


def write_csv(rows, path):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def _wkb_linestring(xy):
    return struct.pack("<BII", 1, 2, len(xy)) + b"".join(struct.pack("<dd", float(x), float(y)) for x, y in xy)


DGN_OPTIONS = {
    # 0.1 mm resolution (10 units of resolution per mm, 1000 mm per m) about a zero global
    # origin; GDAL's default seed file stores coordinates to about 0.01 m only.
    "MASTER_UNIT_NAME": "m", "SUB_UNIT_NAME": "mm", "SUB_UNITS_PER_MASTER_UNIT": "1000",
    "UOR_PER_SUB_UNIT": "10", "ORIGIN": "0,0,0",
}


def write_dgn(al, path, step=1.0):
    """DGN v7 via GDAL's DGN driver (pyogrio). Each element becomes one line string stroked
    every `step` m (elements longer than the DGN v7 vertex limit become complex chains).
    Returns the number of features written, or None if pyogrio is missing."""
    try:
        import pyogrio.raw as praw
    except ImportError:
        return None
    geoms = []
    for e in al.elements:
        n = 1 if e.kind == "line" else max(2, int(math.ceil(e.length / step)))
        t = np.linspace(0.0, e.length, n + 1)
        x, y = e.xy(t)
        geoms.append(_wkb_linestring(list(zip(np.atleast_1d(x), np.atleast_1d(y)))))
    praw.write(str(path), np.array(geoms, dtype=object), field_data=[], fields=[], driver="DGN",
               geometry_type="LineString", crs="EPSG:3414", dataset_options=DGN_OPTIONS)
    return len(geoms)


def _parse_wkb(g):
    """(points, bytes used) for a WKB LineString or MultiLineString (2D)."""
    bo = "<" if g[0] == 1 else ">"
    t = struct.unpack(bo + "I", g[1:5])[0]
    if t == 2:
        n = struct.unpack(bo + "I", g[5:9])[0]
        return [struct.unpack(bo + "dd", g[9 + 16 * i: 25 + 16 * i]) for i in range(n)], 9 + 16 * n
    if t == 5:
        k = struct.unpack(bo + "I", g[5:9])[0]
        off, pts = 9, []
        for _ in range(k):
            p, used = _parse_wkb(g[off:])
            off += used
            pts += p if not pts else p[1:]
        return pts, off
    raise ValueError("unexpected WKB geometry type %d" % t)


def read_dgn(path):
    """Vertices of every feature (complex chains are joined back into one line)."""
    import pyogrio.raw as praw
    _, _, geometry, _ = praw.read(str(path))
    return [_parse_wkb(bytes(g))[0] for g in geometry]
