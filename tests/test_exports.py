"""LandXML schema validity and read-back, DXF and DGN round trips, setting-out table."""
import math

import numpy as np
import pytest
from lxml import etree

from conftest import EXPORT_DGN, EXPORT_DXF, EXPORT_XML, ROOT, SETOUT, load_csv, load_json
from railalign import exports, landxml
from railalign import geometry as G

XSD = ROOT / "data" / "schema" / "LandXML-1.2.xsd"


@pytest.fixture(scope="module")
def back():
    return landxml.read(EXPORT_XML)


def test_committed_landxml_is_valid_against_the_official_xsd():
    ok, errors = landxml.validate(EXPORT_XML, XSD)
    assert ok, errors[:5]
    rep = load_json("results/exports.json")["landxml"]
    assert rep["valid"] is True and rep["errors"] == []


def test_validator_rejects_broken_landxml(tmp_path):
    """The schema check can fail: a Spiral without its required spiType, and a Curve with an
    invalid rotation keyword, are both rejected."""
    text = EXPORT_XML.read_text(encoding="utf-8")
    bad1 = tmp_path / "bad1.xml"
    bad1.write_text(text.replace(' spiType="clothoid"', "", 1), encoding="utf-8")
    assert not landxml.validate(bad1, XSD)[0]
    bad2 = tmp_path / "bad2.xml"
    bad2.write_text(text.replace('rot="cw"', 'rot="clockwise"', 1).replace('rot="ccw"', 'rot="anticlockwise"', 1), encoding="utf-8")
    assert not landxml.validate(bad2, XSD)[0]


def test_landxml_readback_matches_elements_table(back):
    rows = load_csv("results/elements.csv")
    assert len(back.elements) == len(rows)
    for e, r in zip(back.elements, rows):
        assert e.kind == r["type"]
        assert e.length == pytest.approx(float(r["length_m"]), abs=2e-3)
        assert e.sta0 == pytest.approx(float(r["chainage_start_m"]), abs=2e-3)
        assert e.x0 == pytest.approx(float(r["start_easting_m"]), abs=1e-3)
        assert e.y0 == pytest.approx(float(r["start_northing_m"]), abs=1e-3)
        if r["radius_m"] != "inf":
            kk = e.k1 if (e.kind == "spiral" and e.k1 != 0) else e.k0
            assert 1.0 / abs(kk) == pytest.approx(float(r["radius_m"]), abs=1e-3)      # CSV: 3 decimals
            assert (kk > 0) == (r["turn"] == "left")


def test_landxml_points_are_northing_easting():
    doc = etree.parse(str(EXPORT_XML))
    ns = {"l": landxml.NS}
    first = doc.find(".//l:CoordGeom/*[1]/l:Start", ns).text.split()
    row = load_csv("results/elements.csv")[0]
    assert float(first[0]) == pytest.approx(float(row["start_northing_m"]), abs=1e-3)
    assert float(first[1]) == pytest.approx(float(row["start_easting_m"]), abs=1e-3)


def test_landxml_stationing_is_continuous(back):
    for a, b in zip(back.elements, back.elements[1:]):
        assert b.sta0 == pytest.approx(a.sta1, abs=1e-5)
        x, y, th = a.end()
        assert math.hypot(x - b.x0, y - b.y0) < 2e-5           # 6-decimal coordinates
    al = load_json("results/fit_summary.json")
    assert back.length == pytest.approx(al["alignment_length_m"], abs=1e-3)


def test_spiral_rotation_and_radii_in_landxml():
    doc = etree.parse(str(EXPORT_XML))
    ns = {"l": landxml.NS}
    curves = {r["curve"]: r for r in load_csv("results/curves.csv")}
    spirals = doc.findall(".//l:Spiral", ns)
    assert spirals
    for sp in spirals:
        name = sp.get("name").split(".")[0]
        c = curves[name]
        assert sp.get("rot") == ("ccw" if c["turn"] == "left" else "cw")
        entry = sp.get("name").endswith(".S1")
        assert (sp.get("radiusStart") == "INF") == entry
        assert (sp.get("radiusEnd") == "INF") == (not entry)
        R = float(sp.get("radiusEnd") if entry else sp.get("radiusStart"))
        assert R == pytest.approx(float(c["radius_m"]), rel=1e-6)
        assert float(sp.get("length")) == pytest.approx(float(c["clothoid_m"]), abs=1e-6)


def test_landxml_writer_round_trip_on_a_known_alignment(tmp_path):
    pis = [(0.0, 0.0), (700.0, 100.0), (1300.0, -300.0), (2000.0, -250.0)]
    al = G.build(pis, [G.Curve(450.0, 70.0, 50.0), G.Curve(800.0, 30.0, 30.0)], sta_start=123.0).alignment
    p = tmp_path / "t.xml"
    p.write_text(landxml.to_xml(al, "t", "test", "2026-01-01", "00:00:00", "0"), encoding="utf-8")
    assert landxml.validate(p, XSD)[0]
    b = landxml.read(p)
    s = np.linspace(al.sta_start, al.sta_end, 500)
    x0, y0, _, _ = al.at_many(s)
    x1, y1, _, _ = b.at_many(s)
    assert np.max(np.hypot(x1 - x0, y1 - y0)) < 1e-5


def test_dxf_round_trip_matches_the_alignment(back):
    d = exports.read_dxf(EXPORT_DXF)
    assert d["units"] == 6                                    # metres
    kinds = [e.kind for e in back.elements]
    assert len(d["lines"]) == kinds.count("line")
    assert len(d["arcs"]) == kinds.count("arc")
    assert len(d["spirals"]) == kinds.count("spiral")
    arcs = [e for e in back.elements if e.kind == "arc"]
    for e, (c, r, a0, a1) in zip(arcs, d["arcs"]):
        assert r == pytest.approx(1.0 / abs(e.k0), abs=1e-4)      # LandXML: 6-decimal points
        x1, y1, _ = e.end()
        start, end = (e.x0, e.y0), (x1, y1)
        if e.k0 < 0:                                          # DXF arcs run anticlockwise
            start, end = end, start
        assert math.dist(start, (c[0] + r * math.cos(math.radians(a0)), c[1] + r * math.sin(math.radians(a0)))) < 1e-4
        assert math.dist(end, (c[0] + r * math.cos(math.radians(a1)), c[1] + r * math.sin(math.radians(a1)))) < 1e-4
    sp = [e for e in back.elements if e.kind == "spiral"]
    for e, pts in zip(sp, d["spirals"]):
        x1, y1, _ = e.end()
        assert math.dist(pts[0], (e.x0, e.y0)) < 1e-4 and math.dist(pts[-1], (x1, y1)) < 1e-4
        mid = pts[len(pts) // 2]
        s, o = back.project([mid[0]], [mid[1]])
        assert abs(o[0]) < 1e-4
    for (p0, p1), e in zip(d["lines"], [e for e in back.elements if e.kind == "line"]):
        assert math.dist(p0, (e.x0, e.y0)) < 1e-4


def test_setout_table_every_20m(back):
    rows = load_csv(SETOUT.relative_to(ROOT).as_posix())
    ch = np.array([float(r["chainage_m"]) for r in rows])
    assert ch[0] == pytest.approx(back.sta_start)
    assert np.all(np.diff(ch[:-1]) == pytest.approx(20.0))
    assert ch[-1] == pytest.approx(back.sta_end, abs=1e-3)
    for r in rows[::25]:
        x, y, th, k = back.at(float(r["chainage_m"]))
        assert float(r["easting_m"]) == pytest.approx(x, abs=2e-4)
        assert float(r["northing_m"]) == pytest.approx(y, abs=2e-4)
        assert float(r["bearing_deg"]) == pytest.approx(G.bearing_deg(th), abs=1e-5)


def test_bearing_column_points_along_the_track(back):
    rows = load_csv(SETOUT.relative_to(ROOT).as_posix())
    for a, b in zip(rows[:40], rows[1:41]):
        de = float(b["easting_m"]) - float(a["easting_m"])
        dn = float(b["northing_m"]) - float(a["northing_m"])
        chord_bearing = math.degrees(math.atan2(de, dn)) % 360.0
        diff = (chord_bearing - float(a["bearing_deg"]) + 180.0) % 360.0 - 180.0
        assert abs(diff) < 2.0


def test_dgn_export_reads_back():
    pytest.importorskip("pyogrio")
    rep = load_json("results/exports.json")["dgn"]
    assert rep["file"] is not None
    geoms = exports.read_dgn(EXPORT_DGN)
    back = landxml.read(EXPORT_XML)
    assert len(geoms) == len(back.elements) == rep["features"]
    for g, e in zip(geoms, back.elements):
        x1, y1, _ = e.end()
        assert math.dist(g[0], (e.x0, e.y0)) < 1e-3
        assert math.dist(g[-1], (x1, y1)) < 1e-3
