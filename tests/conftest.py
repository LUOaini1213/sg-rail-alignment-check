"""Shared fixtures. The whole test session runs with outgoing network blocked, so CI proves
that the tests only use committed files."""
import csv
import json
import socket
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))


class _NoNetwork(socket.socket):
    def connect(self, *a, **k):
        raise RuntimeError("network access is blocked in tests")

    def connect_ex(self, *a, **k):
        raise RuntimeError("network access is blocked in tests")


@pytest.fixture(autouse=True, scope="session")
def _block_network():
    real = socket.socket
    socket.socket = _NoNetwork
    yield
    socket.socket = real


def load_json(rel):
    return json.loads((ROOT / rel).read_text(encoding="utf-8"))


def load_csv(rel):
    with open(ROOT / rel, encoding="utf-8") as f:
        return list(csv.DictReader(f))


EXPORT_XML = ROOT / "exports" / "ewl_tuas_link_pioneer_eb.xml"
EXPORT_DXF = ROOT / "exports" / "ewl_tuas_link_pioneer_eb.dxf"
EXPORT_DGN = ROOT / "exports" / "ewl_tuas_link_pioneer_eb.dgn"
SETOUT = ROOT / "exports" / "ewl_tuas_link_pioneer_eb_setout_20m.csv"
