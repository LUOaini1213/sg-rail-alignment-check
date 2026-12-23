"""Committed inputs are byte-exact, documented and licensed; the CI workflow is valid YAML."""
import hashlib
import re

import yaml

from conftest import ROOT, load_json
from railalign import config as C


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def test_osm_snapshot_hash_and_query_are_recorded():
    meta = load_json(C.RAW_OSM_META)
    assert sha(ROOT / C.RAW_OSM) == meta["sha256"]
    assert (ROOT / C.RAW_OSM).stat().st_size == meta["bytes"]
    assert meta["query"] == C.OVERPASS_QUERY
    assert meta["endpoint"] == C.OVERPASS_ENDPOINT
    assert re.fullmatch(r"\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ", meta["osm_base_timestamp"])
    assert "ODbL" in meta["licence"]


def test_xsd_hash_is_recorded():
    meta = load_json(C.XSD_META)
    assert sha(ROOT / C.XSD) == meta["sha256"]
    assert meta["url"].startswith("http://www.landxml.org/schema/LandXML-1.2/")


def test_criteria_file_cites_clause_and_page_for_every_value():
    crit = load_json(C.CRITERIA)
    assert crit["url"].startswith("https://www.lta.gov.sg/")
    assert len(crit["pdf_sha256"]) == 64
    for k, v in crit.items():
        if isinstance(v, dict) and k not in ("history",):
            assert "clause" in v and "pdf_page" in v, k


def test_sources_doc_lists_every_external_input():
    text = (ROOT / "docs" / "sources.md").read_text(encoding="utf-8")
    for needle in ("overpass-api.de", "landxml.org", "EGD09106A3", "epsg", "ODbL", "Retrieved", "2.2.2.12"):
        assert needle.lower() in text.lower(), needle


def test_ci_workflow_is_valid_and_offline():
    wf = yaml.safe_load((ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8"))
    on = wf.get("on", wf.get(True))
    assert "push" in on and "pull_request" in on
    steps = [s for job in wf["jobs"].values() for s in job["steps"]]
    runs = " ".join(s.get("run", "") for s in steps)
    assert "pytest" in runs and "fetch_osm" not in runs
    assert any(s.get("with", {}).get("python-version") == "3.11" for s in steps)


def test_no_absolute_local_paths_or_secrets_in_committed_text():
    pat = re.compile(r"([A-Z]:[\\/]+Users|/[a-z]/Users/|(?<![\w.])/Users/\w|/home/\w+|AppData|api[_-]?key|BEGIN [A-Z ]*PRIVATE KEY)", re.I)
    for planted in (r"C:\Users\x", "C:" + 2 * "\\" + "Users", "C:/Users/x", "/c/Users/x", "/Users/x", "/home/x"):
        assert pat.search(planted), planted
    for p in ROOT.rglob("*"):
        if any(part in (".git", ".venv", "__pycache__", ".pytest_cache") for part in p.parts) or not p.is_file():
            continue
        if p.suffix.lower() == ".xsd" or p.name == "test_data.py":
            continue
        text = p.read_text(encoding="utf-8", errors="ignore")
        assert not pat.search(text), p


def test_licences_present():
    lic = (ROOT / "LICENSE").read_text(encoding="utf-8")
    assert "MIT License" in lic and "2026 LUOaini1213" in lic
    assert lic.rstrip().endswith("SOFTWARE.")          # nothing appended, so GitHub recognises the licence
    notice = (ROOT / "THIRD_PARTY_NOTICES.md").read_text(encoding="utf-8")
    assert all(s in notice for s in ("ODbL", "LandXML", "Land Transport"))
    assert "ODbL" in (ROOT / "data" / "raw" / "README.md").read_text(encoding="utf-8")
