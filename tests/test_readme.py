"""README.md is exactly the template rendered from results/, and contains no other numbers."""
import re

import pytest

from conftest import ROOT
from railalign import readme

TEMPLATE = (ROOT / "docs" / "README.template.md").read_text(encoding="utf-8")
README = (ROOT / "README.md").read_text(encoding="utf-8")

# identifiers that contain digits but are not results
ALLOWED = [
    r"EW\d\d",                                   # station codes
    r"E/GD/09/106/A\d", r"\bA[123]\b",           # LTA document number / revisions
    r"EPSG:\d+", r"SVY21", r"WGS84",
    r"LandXML[ -]1\.2",
    r"\bcl\. \d+(\.\d+)+(-\d+(\.\d+)+)?",        # clause references and ranges
    r"Chapter \d\b", r"Figure \d\.\d",
    r"Python 3\.11", r"DGN v7", r"\^2", r"SHA-256",
    r"[\w./-]*\d[\w./-]*\.(csv|json|xml|dxf|dgn|png|py|md|xsd|txt)",   # file names
    r"(?m)^#+ \d+\.",                            # section numbers
    r"(?m)^\d+\. ",                              # numbered list markers
]


def test_readme_is_the_rendered_template():
    assert README == readme.render(TEMPLATE)


def static_text():
    return readme.PLACEHOLDER.sub("", TEMPLATE)


def test_no_number_outside_placeholders():
    text = static_text()
    for pat in ALLOWED:
        text = re.sub(pat, "", text)
    stray = sorted(set(re.findall(r"[^\s]*\d[^\s]*", text)))
    assert not stray, "numbers not taken from results/: %s" % stray


def test_audit_catches_a_planted_number():
    text = static_text() + "\nThe sharpest curve is 347 m.\n"
    for pat in ALLOWED:
        text = re.sub(pat, "", text)
    assert re.findall(r"\d", text)


def test_placeholders_only_read_results(tmp_path):
    with pytest.raises(ValueError):
        readme.resolve("j:data/criteria/lta_cdc_a3_ch2.json:track_gauge_mm.value")
    with pytest.raises(ValueError):
        readme.resolve("c:data/raw/osm_ewl_tuas.meta.json:x=y:z")


def test_disclaimer_is_at_the_top():
    head = " ".join(README[:900].split())
    for phrase in ("Personal project built from open data", "not an LTA design", "not an as-built record",
                   "inferred from OpenStreetMap geometry", "not engineering advice"):
        assert phrase in head, phrase


def test_no_commercial_design_software_is_named():
    """Nothing was opened in commercial rail / CAD software, so no such product is named."""
    for text in (README, (ROOT / "docs" / "sources.md").read_text(encoding="utf-8")):
        assert not re.search(r"MicroStation|OpenRail|OpenRoads|Bentley|Civil ?3D|AutoCAD", text, re.I)
    assert "not opened in any" in " ".join(README.split())


def test_figures_referenced_exist():
    for rel in re.findall(r"\]\((figures/[^)]+)\)", README):
        assert (ROOT / rel).is_file(), rel
