# data/raw - OpenStreetMap snapshot

`osm_ewl_tuas.json` is the Overpass API response, stored byte-for-byte as received.
`osm_ewl_tuas.meta.json` records the query, the endpoint, the OSM base timestamp, the
retrieval time and the SHA-256 of the JSON file; `tests/test_data.py` re-checks the hash.

Licence: data (c) OpenStreetMap contributors, available under the Open Database Licence
(ODbL) 1.0 - <https://www.openstreetmap.org/copyright>,
<https://opendatacommons.org/licenses/odbl/1-0/>. The fitted alignment, tables and exports in
`results/` and `exports/` are derived from this data and are offered under the same licence;
the figures in `figures/` carry the attribution.

OpenStreetMap geometry is traced by volunteers, mostly from aerial imagery. It is not survey
data, its accuracy is not stated, and it can change at any time; this snapshot is the input
of every number in the repository. `scripts/fetch_osm.py` downloads a new snapshot (network
needed; not used by the tests or CI).
