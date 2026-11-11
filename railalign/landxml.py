"""LandXML 1.2 export, schema validation and read-back of a horizontal alignment.

Schema facts used (LandXML-1.2.xsd, see data/schema/LandXML-1.2.meta.json):
  * points are written "northing easting";
  * Line(Start, End), Curve(Start, Center, End, PI; rot cw|ccw), Spiral(Start, PI, End;
    length, radiusStart, radiusEnd, rot, spiType) - an infinite radius is written "INF";
  * horizontal directions are measured anticlockwise from north in Units/@directionUnit.
"""
import math
from xml.sax.saxutils import quoteattr

import numpy as np
from lxml import etree

from . import geometry as G

NS = "http://www.landxml.org/schema/LandXML-1.2"
XSI = "http://www.w3.org/2001/XMLSchema-instance"


def _f(v, nd=6):
    return ("%.*f" % (nd, v)).rstrip("0").rstrip(".") if nd else "%d" % v


def _pt(x, y):
    return "%.6f %.6f" % (y, x)            # LandXML order: northing easting


def _dir(theta):
    """Direction anticlockwise from north, decimal degrees."""
    return (math.degrees(theta) - 90.0) % 360.0


def _line_intersection(p, a, q, b):
    """Intersection of p + t*(cos a, sin a) and q + u*(cos b, sin b)."""
    d1 = np.array([math.cos(a), math.sin(a)])
    d2 = np.array([math.cos(b), math.sin(b)])
    m = np.array([[d1[0], -d2[0]], [d1[1], -d2[1]]])
    t = np.linalg.solve(m, np.subtract(q, p))
    return np.asarray(p) + t[0] * d1


def to_xml(al, name, desc, date, time, app_version):
    """Serialise an Alignment (CoordGeom only: no profile, no cant - neither is known here)."""
    out = ['<?xml version="1.0" encoding="UTF-8"?>',
           '<LandXML xmlns="%s" xmlns:xsi="%s" xsi:schemaLocation="%s http://www.landxml.org/schema/LandXML-1.2/LandXML-1.2.xsd" '
           'version="1.2" date="%s" time="%s" language="English">' % (NS, XSI, NS, date, time),
           '  <Units><Metric areaUnit="squareMeter" linearUnit="meter" volumeUnit="cubicMeter" temperatureUnit="celsius" '
           'pressureUnit="milliBars" angularUnit="decimal degrees" directionUnit="decimal degrees"/></Units>',
           '  <CoordinateSystem name="SVY21 / Singapore TM" epsgCode="3414" horizontalDatum="SVY21" '
           'desc="Grid coordinates; points are northing easting"/>',
           '  <Project name="sg-rail-alignment-check" desc=%s/>' % quoteattr(desc),
           '  <Application name="sg-rail-alignment-check" version="%s" manufacturer="LUOaini1213" '
           'manufacturerURL="https://github.com/LUOaini1213" desc="Reconstructed from OpenStreetMap; not survey data"/>' % app_version,
           '  <Alignments name="reconstructed">',
           '    <Alignment name=%s length="%s" staStart="%s" desc=%s>' % (quoteattr(name), _f(al.length), _f(al.sta_start), quoteattr(desc)),
           '      <CoordGeom>']
    for e in al.elements:
        x0, y0 = e.x0, e.y0
        x1, y1, th1 = e.end()
        lab = quoteattr(e.label)
        if e.kind == "line":
            out.append('        <Line name=%s staStart="%s" length="%s" dir="%s"><Start>%s</Start><End>%s</End></Line>' % (
                lab, _f(e.sta0), _f(e.length), _f(_dir(e.theta0), 8), _pt(x0, y0), _pt(x1, y1)))
        elif e.kind == "arc":
            k = e.k0
            R = 1.0 / abs(k)
            cx, cy = x0 - math.sin(e.theta0) / k, y0 + math.cos(e.theta0) / k
            pi = _line_intersection((x0, y0), e.theta0, (x1, y1), th1)
            rot = "ccw" if k > 0 else "cw"
            out.append('        <Curve name=%s rot="%s" crvType="arc" radius="%s" length="%s" staStart="%s" dirStart="%s" dirEnd="%s" delta="%s">'
                       '<Start>%s</Start><Center>%s</Center><End>%s</End><PI>%s</PI></Curve>' % (
                           lab, rot, _f(R), _f(e.length), _f(e.sta0), _f(_dir(e.theta0), 8), _f(_dir(th1), 8),
                           _f(math.degrees(abs(th1 - e.theta0)), 8), _pt(x0, y0), _pt(cx, cy), _pt(x1, y1), _pt(*pi)))
        else:
            kmax = e.k1 if e.k1 != 0 else e.k0
            R = 1.0 / abs(kmax)
            entry = e.k0 == 0
            rot = "ccw" if kmax > 0 else "cw"
            pi = _line_intersection((x0, y0), e.theta0, (x1, y1), th1)
            out.append('        <Spiral name=%s length="%s" radiusStart="%s" radiusEnd="%s" rot="%s" spiType="clothoid" staStart="%s" '
                       'dirStart="%s" dirEnd="%s" constant="%s"><Start>%s</Start><PI>%s</PI><End>%s</End></Spiral>' % (
                           lab, _f(e.length), "INF" if entry else _f(R), _f(R) if entry else "INF", rot, _f(e.sta0),
                           _f(_dir(e.theta0), 8), _f(_dir(th1), 8), _f(math.sqrt(R * e.length)),
                           _pt(x0, y0), _pt(*pi), _pt(x1, y1)))
    out.append('      </CoordGeom>')
    out += ['    </Alignment>', '  </Alignments>', '</LandXML>', '']
    return "\n".join(out)


def validate(xml_path, xsd_path):
    """(ok, list of error strings) from lxml XMLSchema validation."""
    schema = etree.XMLSchema(etree.parse(str(xsd_path)))
    doc = etree.parse(str(xml_path))
    ok = schema.validate(doc)
    return ok, [str(e) for e in schema.error_log]


def _xy(el):
    n, e = map(float, el.text.split()[:2])
    return e, n


def read(xml_path):
    """Rebuild an Alignment from the CoordGeom of the first Alignment (independent of the writer)."""
    doc = etree.parse(str(xml_path))
    ns = {"l": NS}
    al = doc.find(".//l:Alignment", ns)
    sta = float(al.get("staStart"))
    elements = []
    for el in al.find("l:CoordGeom", ns):
        tag = etree.QName(el).localname
        start = _xy(el.find("l:Start", ns))
        end = _xy(el.find("l:End", ns))
        if tag == "Line":
            L = math.dist(start, end)
            th = math.atan2(end[1] - start[1], end[0] - start[0])
            elements.append(G.Element("line", sta, L, start[0], start[1], th, 0.0, 0.0, el.get("name", "")))
        elif tag == "Curve":
            c = _xy(el.find("l:Center", ns))
            R = math.dist(start, c)
            sgn = 1.0 if el.get("rot") == "ccw" else -1.0
            a0 = math.atan2(start[1] - c[1], start[0] - c[0])
            a1 = math.atan2(end[1] - c[1], end[0] - c[0])
            sweep = (a1 - a0) % (2 * math.pi) if sgn > 0 else (a0 - a1) % (2 * math.pi)
            L = R * sweep
            th = a0 + sgn * math.pi / 2
            elements.append(G.Element("arc", sta, L, start[0], start[1], th, sgn / R, sgn / R, el.get("name", "")))
        else:
            pi = _xy(el.find("l:PI", ns))
            L = float(el.get("length"))
            rs, re_ = el.get("radiusStart"), el.get("radiusEnd")
            sgn = 1.0 if el.get("rot") == "ccw" else -1.0
            k0 = 0.0 if rs == "INF" else sgn / float(rs)
            k1 = 0.0 if re_ == "INF" else sgn / float(re_)
            th = math.atan2(pi[1] - start[1], pi[0] - start[0])
            elements.append(G.Element("spiral", sta, L, start[0], start[1], th, k0, k1, el.get("name", "")))
        sta += elements[-1].length
    return G.Alignment(elements)
