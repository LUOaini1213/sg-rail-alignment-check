# sg-rail-alignment-check

**Personal project built from open data. It is not an LTA design, not an as-built record,
not a survey and not engineering advice.** The alignment is inferred from OpenStreetMap
geometry (volunteer-mapped), and the design rules are read from a public LTA document;
nothing here was checked against LTA records, drawings or the track itself. Not affiliated
with LTA or any rail operator.

The repository reconstructs the horizontal alignment of one Singapore MRT track from
OpenStreetMap, checks its curves against the cant, cant-deficiency and transition rules of
LTA's *Civil Design Criteria* (E/GD/09/106/A3, Chapter 2 Track Alignment), and writes the
result in standard exchange formats: LandXML 1.2 (validated against the official schema),
DXF, DGN v7 and a chainage / setting-out table. Everything was produced with open-source
Python libraries; no commercial rail or CAD design software was used, and the exports
were not opened in any.

Every number below is read from a file in `results/` written by `scripts/run_all.py`;
`tests/test_readme.py` re-renders this page and fails if any number differs or if a number
appears that does not come from a results file.

![Plan of the reconstructed alignment](figures/plan.png)

## Results at a glance

| | |
|---|---|
| Segment | East West Line, eastbound track, Tuas Link (EW33) to just past Pioneer (EW28): 10.03 km, 6 stations; viaduct throughout (OSM `bridge=yes` on every way) |
| Input | 165 OpenStreetMap vertices (median spacing 34.7 m), snapshot 2026-11-08T19:27:05Z |
| Fitted alignment | 60 elements: 25 tangents, 10 clothoids, 25 circular arcs (7 main curves, 18 small deflections) |
| Fit residual | OSM vertices lie 0.49 m RMS from the fitted alignment (95th percentile 1.10 m, max 2.19 m) |
| Radii of the main curves | 342 - 480 m. Well determined for C1, C9, C15, C20 (342 - 349 m); for C21, C23, C24 the radius moves by more than 10 % (or the curve is lost) with the unknown transition length, a processing choice or the use of the other track |
| Transition lengths | not determinable from OSM: for 6 of 7 main curves the data cannot reject "no transition at all", and for 3 they cannot reject the longest length tried (140 m) |
| CDC radius limit | 4 of 7 main curves have a fitted radius below the 400 m absolute minimum that the current CDC sets for new above-ground mainline (cl. 2.2.1.7); for 4 (C1, C9, C15, C20) that holds over the whole Monte Carlo range, for every transition length the data allow and in every re-fit variant below. The design-check section explains what this does and does not mean |
| Speed by radius | 81 - 82 km/h for the well-determined curves with Maximum cant + deficiency. All main curves: 81 - 96 km/h with Maximum cant + deficiency, 87 - 103 km/h with the Absolute maximum (concrete track assumed); the upper ends come from curves whose radius is not determined |
| LandXML | 60 elements, schema-valid: yes (0 errors); read back to within 0.003 mm |
| Tests | 83 pytest tests; 30 of 30 deliberate bugs caught (mutation test, below) |

## 1. Data

* **Track:** the Overpass API query, the OSM base timestamp and the SHA-256 of the response
  are stored next to the response in `data/raw/`. The query takes `railway=subway` ways
  without a `service=*` tag (running lines, not sidings or depot tracks), the subway station
  nodes and the platform polygons. The running ways named East West Line are chained by
  shared nodes; OSM's `railway:preferred_direction` tags identify the track used by trains
  towards Pioneer (eastbound), which is analysed. The other track is used as a check.
* **Projection:** WGS84 to SVY21 / Singapore TM (EPSG:3414) with pyproj; PROJ's operation
  (Inverse of SVY21 to WGS 84 (1)) has a stated accuracy of 1 m, which affects absolute
  coordinates, not radii.
* **Design rules:** values from LTA Civil Design Criteria for Civil & Structural Works, E/GD/09/106/A3 (Dec 2025), Chapter 2 Track Alignment, transcribed with
  clause and page in `data/criteria/lta_cdc_a3_ch2.json`. Sources, retrieval dates and hashes
  are in [docs/sources.md](docs/sources.md).

## 2. Reconstruction

1. **Curvature diagram.** The OSM line is resampled, its heading is smoothed with a Gaussian
   (std 25 m) and differentiated. Stretches turning the same way that deflect
   by at least 1.5 degrees become curves; those deflecting at least
   10 degrees are *main curves*.
2. **Layout model.** Tangent intersection points (PIs), a radius per curve and a clothoid
   length per main curve define the alignment through the standard unequal-transition
   formulas; tangents, clothoids and arcs are then integrated element by element.
3. **Least squares.** All PIs and the main-curve radii are fitted together to minimise the
   lateral offsets of the OSM vertices (exact projection onto the alignment). The straight
   chords between vertices are not used as data: on a curve a chord lies inside the arc, so
   points taken along it would pull the fit inwards (fitting them is one of the
   sensitivity variants below).
4. **Transition lengths** are chosen per main curve from a grid
   (0 - 140 m in steps of 10 m; one length for entry and exit) by re-fitting the curve
   and its neighbours for each length and keeping the lowest sum of squared vertex offsets.
5. **Small deflections** (13 of the 18 begin within 300 m of a station, where the two
   mapped tracks move apart and back) turn by 0.0 - 5.7 degrees and contain only a few
   vertices, so their radius cannot be identified. They are modelled as plain arcs with an
   **assumed** radius of 1000 m (smaller where two curves would otherwise overlap); the
   PIs are fitted.

| Curve | Turn | Deflection (deg) | Radius R (m) | R, Monte Carlo 2.5-97.5 % (m) | Clothoid, best fit (m) | Clothoid lengths not rejected (m) | R over those lengths (m) | Arc length (m) | TS chainage (m) | ST chainage (m) |
|---|---|---|---|---|---|---|---|---|---|---|
| C1 | left | 68.2 | 349.4 | 346.1 - 354.2 | 30 | 0 - 100 | 346 - 350 | 385.9 | 528 | 974 |
| C9 | left | 90.4 | 349.4 | 348.8 - 351.7 | 120 | 0 - 140+ | 349 - 351 | 431.0 | 3516 | 4187 |
| C15 | right | 53.0 | 341.6 | 334.6 - 348.7 | 130 | 50 - 140+ | 339 - 354 | 186.2 | 5328 | 5774 |
| C20 | left | 73.1 | 345.7 | 344.1 - 350.7 | 90 | 0 - 120 | 341 - 349 | 351.3 | 7621 | 8152 |
| C21 | right | 20.4 | 405.5 | 333.8 - 459.8 | 0 | 0 - 120 | 309 - 402 | 144.2 | 8175 | 8319 |
| C23 | right | 39.5 | 406.5 | 397.5 - 414.2 | 10 | 0 - 140+ | 379 - 406 | 270.1 | 8931 | 9221 |
| C24 | right | 10.4 | 479.8 | 109.1 - 653.5 | 0 | 0 - 100 | 204 - 537 | 87.0 | 9356 | 9443 |

*Monte Carlo:* 8 re-fits after adding Gaussian noise of 0.62 m (the residual
standard error: sum of squares over vertices minus fitted parameters) to every OSM vertex,
transition lengths held, started from the baseline solution. 8 of the 8 re-fits
converged with elements overlapping by no more than 5 mm (`results/monte_carlo.csv`, columns
`converged` and `overlap_mm`); so few runs make the range indicative only. *Clothoid lengths not rejected:* grid lengths whose
sum of squared vertex offsets is within the chi-square (1 dof, 95 %) threshold of the best
("+": the interval reaches the end of the grid); lengths whose local re-fit was not accepted
(elements overlapping by more than 5 mm, or the solver stopping early) are left out. *R over those lengths:* the radius re-fitted
for each of them - radius and transition length trade off against each other, so this range
is usually the wider and more honest uncertainty. Where the fitted radius lies outside that range,
the full re-fit settled in a different local minimum from the local profile: the radius of
that curve is not determined by the data.

![Curvature diagram and residuals](figures/curvature.png)

### How sensitive are the radii?

Change of each main-curve radius (m) when one processing choice is changed; "n/m" = no
matching curve found in that variant.

| Variant (change in R vs baseline, m) | C1 | C9 | C15 | C20 | C21 | C23 | C24 |
|---|---|---|---|---|---|---|---|
| segmentation sigma 15 m | -0.2 | -0.1 | -3.1 | +0.2 | +80.8 | +41.5 | +35.0 |
| segmentation sigma 50 m | -0.2 | +0.7 | -8.7 | +3.9 | +20.1 | +167.4 | n/m |
| fit to OSM line densified to 10 m | -3.1 | -1.5 | +1.9 | -0.9 | -12.1 | +6.8 | +5.2 |
| minor-curve radius assumed 2000 m | +0.0 | -0.0 | -0.3 | -0.0 | -0.0 | -0.0 | +1.5 |
| other track (westbound) | -0.3 | +2.6 | -10.5 | +5.7 | +29.9 | +78.2 | n/m |
| curvature plateau, sigma 15 m (no fit) | -48.7 | -37.7 | -13.3 | -83.5 | -48.8 | -112.8 | -65.6 |
| curvature plateau, sigma 25 m (no fit) | -25.7 | -7.9 | -2.7 | -26.8 | -2.3 | -39.2 | +47.1 |
| curvature plateau, sigma 50 m (no fit) | -4.1 | -1.7 | +5.2 | -8.8 | +86.6 | +10.5 | n/m |

* Fit choices (smoothing used for segmentation, fitting the densified OSM line instead of the
  vertices, assumed radius of the small curves) move the radii of the well-determined curves
  (C1, C9, C15, C20) by at most 8.7 m, and those of C21, C23, C24 by up to
  167 m.
* The **other track** is a separately drawn OSM line (whether it was traced independently
  is not known); for the well-determined curves its radii differ by -10.5 to +5.7 m. Part of that is real (the inner and outer
  tracks of a curve differ by the track spacing), the rest is mapping noise.
* Reading the radius off the smoothed curvature diagram without fitting is biased by the
  smoothing: with the heaviest smoothing it is -9 to +87 m off the fitted value.

![Transition-length profiles](figures/transitions.png)

## 3. Design check (LTA CDC A3 Chapter 2)

The check compares the reconstructed geometry with the current criteria for *new* works.
The line was built earlier and is not claimed to have been designed to this revision; the
criteria themselves provide for values beyond their limits where justified and accepted by
the Authority (cl. 2.1.2); and the geometry is OSM's, not surveyed. A value outside a limit
here is therefore a question to put to the record drawings, not a finding about the
railway. The track form of the viaduct is not known from OSM: concrete track is assumed
(ballasted-track limits are in `results/design_check.csv`).

* Equilibrium cant D_eq = D + I = 11.82 V^2/R (cl. 2.2.2.12, 1435 mm gauge).
* Speed by radius: V = sqrt(R (D_max + I_max) / 11.82) with D_max / I_max = 125 / 100 mm (Maximum) or
  150 / 110 mm (Absolute maximum), cl. 2.2.2.13-2.2.2.14. It assumes transitions long enough for that speed.
* The clothoid length that speed needs follows cl. 2.2.3.5-2.2.3.7 (cant gradient, rate of
  change of cant and of cant deficiency); with the longest clothoid the OSM data still allow,
  the speed is re-computed with the applied cant optimised in 5 mm steps.

| Curve | R (m) | R vs CDC cl. 2.2.1.7 | Speed by radius, Maximum limits (km/h; Monte Carlo range) | ... over the R range of the plausible clothoids (km/h) | Speed by radius, Absolute limits (km/h) | Clothoid needed for the Maximum-limit speed (m) | Longest clothoid OSM allows (m) | Speed with that clothoid, Maximum limits (km/h) |
|---|---|---|---|---|---|---|---|---|
| C1 | 349.4 | below absolute minimum | 81.6 (81.2 - 82.1) | 81.1 - 81.6 | 87.7 | 82 | 100 | 81.6 |
| C9 | 349.4 | below absolute minimum | 81.6 (81.5 - 81.8) | 81.5 - 81.7 | 87.7 | 82 | 140+ | 81.6 |
| C15 | 341.6 | below absolute minimum | 80.6 (79.8 - 81.5) | 80.3 - 82.0 | 86.7 | 81 | 140+ | 80.6 |
| C20 | 345.7 | below absolute minimum | 81.1 (80.9 - 81.7) | 80.6 - 81.5 | 87.2 | 81 | 120 | 81.1 |
| C21 | 405.5 | below minimum | 87.9 (79.7 - 93.6) | 76.8 - 87.4 | 94.4 | 88 | 120 | 87.9 |
| C23 | 406.5 | below minimum | 88.0 (87.0 - 88.8) | 84.9 - 88.0 | 94.6 | 88 | 140+ | 88.0 |
| C24 | 479.8 | below minimum | 95.6 (45.6 - 111.5) | 62.4 - 101.1 | 102.7 | 96 | 100 | 95.6 |

Equilibrium cant / cant deficiency (I) or excess (E) in mm with an **assumed** applied cant of
125 mm; "(>Max)" / "(>Abs)" mark deficiencies above the Maximum / Absolute maximum:

| Curve | 40 km/h | 50 km/h | 60 km/h | 70 km/h | 80 km/h | 90 km/h | 100 km/h |
|---|---|---|---|---|---|---|---|
| C1 | 54 / E 71 | 85 / E 40 | 122 / E 3 | 166 / I 41 | 216 / I 91 | 274 / I 149 (>Abs) | 338 / I 213 (>Abs) |
| C9 | 54 / E 71 | 85 / E 40 | 122 / E 3 | 166 / I 41 | 217 / I 92 | 274 / I 149 (>Abs) | 338 / I 213 (>Abs) |
| C15 | 55 / E 70 | 87 / E 38 | 125 / E 0 | 170 / I 45 | 221 / I 96 | 280 / I 155 (>Abs) | 346 / I 221 (>Abs) |
| C20 | 55 / E 70 | 85 / E 40 | 123 / E 2 | 168 / I 43 | 219 / I 94 | 277 / I 152 (>Abs) | 342 / I 217 (>Abs) |
| C21 | 47 / E 78 | 73 / E 52 | 105 / E 20 | 143 / I 18 | 187 / I 62 | 236 / I 111 (>Abs) | 292 / I 167 (>Abs) |
| C23 | 47 / E 78 | 73 / E 52 | 105 / E 20 | 142 / I 17 | 186 / I 61 | 236 / I 111 (>Abs) | 291 / I 166 (>Abs) |
| C24 | 39 / E 86 | 62 / E 63 | 89 / E 36 | 121 / E 4 | 158 / I 33 | 200 / I 75 | 246 / I 121 (>Abs) |

![Speed each curve would support](figures/speed.png)

**Platforms** (cl. 2.2.1.9: track through platforms straight, curves at least
20 m from the platform end), for the stations whose platforms are mapped in OSM:

| Station | Platform from (m) | to (m) | Gap to curve before (m) | Gap to curve after (m) | Straight incl. clearance |
|---|---|---|---|---|---|
| Joo Koon (EW29) | 6828 | 6962 | 20.0 | 55.0 | yes |
| Pioneer (EW28) | 9480 | 9614 | 36.5 | 21.5 | yes |

The curves next to the platforms are small deflections whose extent depends on the assumed
radius, so this check is indicative only. Joo Koon clears the limit by a few centimetres, much
less than the uncertainty of the fit: read its "yes" as undecided.

## 4. Exports (`exports/`)

| File | Content |
|---|---|
| `ewl_tuas_link_pioneer_eb.xml` | LandXML 1.2 alignment: Line / Spiral (clothoid) / Curve elements with stationing, SVY21 coordinates (northing easting), validated against `data/schema/LandXML-1.2.xsd` |
| `ewl_tuas_link_pioneer_eb.dxf` | DXF (metres): tangents as LINE, arcs as ARC, clothoids as polylines, the OSM line, key points and chainage ticks on separate layers |
| `ewl_tuas_link_pioneer_eb.dgn` | DGN v7 written with GDAL's DGN driver (each element stroked as a line string); read back with GDAL only |
| `ewl_tuas_link_pioneer_eb_setout_20m.csv` | chainage, easting, northing, bearing and curvature every 20 m (503 rows) |
| `ewl_tuas_link_pioneer_eb_keypoints.csv` | TS / SC / CS / ST (or TC / CT) points with coordinates, bearing, radius, clothoid length, speed by radius and assumed cant (not every field that CDC cl. 2.2.5.2 lists: no cant gradient or rates of change) |

Chainages start at zero at the start of the segment; they are not LTA chainages.

## 5. Tests and mutation testing

`pytest` runs 83 tests offline on the committed files (network access is blocked
inside the test session): clothoid integration against the series in CDC Figure 2.1,
PI-layout closure and continuity, projection round trips, the cant arithmetic against hand
calculations, a noise-free synthetic track whose radii and transitions are recovered,
LandXML schema validity plus negative cases the validator must reject, LandXML / DXF / DGN
read-back, re-computation of the results tables, and this README.

`scripts/mutation_test.py` then plants 30 deliberate bugs one at a time in a copy of
the code (each must compile; the unmodified suite must pass first) and re-runs the
81 fast tests (left out: the slow re-fit, and the README-render test, since the README quotes
the report being written). The first round, with the suite as first
written, caught 23 of 30; the survivors (M16, M18, M19, M24, M25, M27, M28) showed real gaps, and the tests
added for them are in `tests/test_round2.py`. The current suite catches 30 of 30:

| # | File | Planted bug | Round one | Final | First failing test |
|---|---|---|---|---|---|
| M01 | `geometry.py` | clothoid heading integrated with the wrong quadratic term | killed | killed | `test_exports.py::test_landxml_stationing_is_continuous` |
| M02 | `geometry.py` | arc closed form: wrong sign of the northing term | killed | killed | `test_exports.py::test_landxml_stationing_is_continuous` |
| M03 | `geometry.py` | unequal transitions: shifts swapped in the entry tangent length | killed | killed | `test_geometry.py::test_pi_layout_closes_on_its_tangents[1.0]` |
| M04 | `geometry.py` | abscissa k of the shifted tangent point approximated | killed | killed | `test_geometry.py::test_shift_and_tangent_abscissa_series` |
| M05 | `geometry.py` | circular arc length: entry clothoid angle doubled | killed | killed | `test_geometry.py::test_pi_layout_closes_on_its_tangents[1.0]` |
| M06 | `geometry.py` | bearing measured anticlockwise | killed | killed | `test_exports.py::test_setout_table_every_20m` |
| M07 | `geometry.py` | projection Newton step with the wrong derivative | killed | killed | `test_geometry.py::test_projection_round_trip` |
| M08 | `geometry.py` | TS placed on the wrong side of the PI | killed | killed | `test_fit.py::test_detect_finds_both_curves_with_their_turn_and_deflection` |
| M09 | `fit.py` | segmentation: deflection sign flipped | killed | killed | `test_fit.py::test_detect_finds_both_curves_with_their_turn_and_deflection` |
| M10 | `fit.py` | profile picks the worst clothoid length | killed | killed | `test_fit.py::test_clean_synthetic_recovers_radii_and_transitions` |
| M11 | `geometry.py` | lateral offset sign flipped (right = +) | killed | killed | `test_geometry.py::test_projection_round_trip` |
| M12 | `fit.py` | densify leaves gaps longer than the step | killed | killed | `test_fit.py::test_densify_keeps_vertices_and_limits_gaps` |
| M13 | `design.py` | equilibrium cant linear in speed | killed | killed | `test_design.py::test_equilibrium_cant_hand_values` |
| M14 | `design.py` | applied cant rounded to nearest 5 mm instead of up | killed | killed | `test_design.py::test_applied_cant_rounds_up_in_5mm_steps` |
| M15 | `design.py` | lateral acceleration divided by the gauge, not the 1500 mm track centres | killed | killed | `test_design.py::test_lateral_acceleration_formula` |
| M16 | `design.py` | deficiency-rate term uses the cant-rate limit | survived | killed | `test_round2.py::test_deficiency_term_uses_its_own_rate_limit` |
| M17 | `design.py` | speed bound ignores the cant actually applied | killed | killed | `test_design.py::test_permissible_speed_is_feasible_and_maximal[420-90-desirable]` |
| M18 | `design.py` | a curve with one short transition still treated as transitioned | survived | killed | `test_round2.py::test_one_short_transition_makes_the_curve_untransitioned` |
| M19 | `design.py` | absolute limit set uses the Maximum applied cant | survived | killed | `test_round2.py::test_limit_sets_are_the_cdc_values` |
| M20 | `landxml.py` | LandXML points written easting northing | killed | killed | `test_exports.py::test_landxml_writer_round_trip_on_a_known_alignment` |
| M21 | `landxml.py` | LandXML Curve rotation inverted | killed | killed | `test_exports.py::test_landxml_writer_round_trip_on_a_known_alignment` |
| M22 | `landxml.py` | Spiral radiusStart/radiusEnd swapped | killed | killed | `test_exports.py::test_landxml_writer_round_trip_on_a_known_alignment` |
| M23 | `landxml.py` | reader: arc start heading reversed | killed | killed | `test_exports.py::test_landxml_stationing_is_continuous` |
| M24 | `exports.py` | DXF arc angles swapped for the wrong turn direction | survived | killed | `test_round2.py::test_dxf_writer_round_trip_both_turn_directions` |
| M25 | `exports.py` | set-out table: maths angle instead of bearing | survived | killed | `test_round2.py::test_setout_rows_bearings_on_a_known_alignment` |
| M26 | `readme.py` | README values allowed from any file | killed | killed | `test_readme.py::test_placeholders_only_read_results` |
| M27 | `pipeline.py` | profile interval threshold doubled | survived | killed | `test_round2.py::test_profile_interval_threshold` |
| M28 | `pipeline.py` | curve matching ignores the turn direction | survived | killed | `test_round2.py::test_curve_matching_respects_turn_direction` |
| M29 | `osm.py` | direction of travel read backwards (tracks swapped) | killed | killed | `test_results.py::test_segment_matches_the_snapshot` |
| M30 | `osm.py` | segment cut at the last station instead of beyond it | killed | killed | `test_results.py::test_segment_matches_the_snapshot` |

## Limitations

* OSM is not survey data. The fitted coordinates inherit its unknown absolute error; the
  WGS84-to-SVY21 step adds its own (stated accuracy in docs/sources.md).
* Transition lengths, and the radii of the small deflections, are not determinable from
  this data; speeds that depend on them are bounds, not estimates. Entry and exit
  transitions are given one common length per curve.
* The Monte Carlo only models independent random noise at each vertex, and has only
  8 runs, so its percentile range is coarse. Systematic mapping effects (an imagery
  offset, a mapper cutting corners) are not in it; the other-track comparison is the
  only, partial, check on those.
* The curve detection thresholds and the assumed radius of the small deflections are
  choices; their effect on the main radii is in the sensitivity table, not removed.
* Horizontal alignment only: no vertical profile, no turnouts or crossovers, one track.
* Cut for time: the Monte Carlo and the sensitivity study were run at a reduced size (the
  run count above; one densified-line spacing and one alternative small-curve radius),
  and only one segment of one line was reconstructed.
* Applied cant, track form, vertical alignment and the line's real speed profile are not
  public in this data; they are labelled assumptions where used.
* The exports were checked only with open-source readers (lxml against the LandXML schema,
  ezdxf, GDAL). They were not opened in any commercial design package, so import behaviour
  there is untested.

## Repository layout

| Path | Content |
|---|---|
| `railalign/` | `osm.py` (snapshot, track chaining, SVY21), `geometry.py` (elements, clothoids, PI layout, projection), `fit.py` (segmentation, least squares, clothoid profiles), `design.py` (CDC cant / speed / transition rules), `landxml.py`, `exports.py` (DXF, DGN, set-out), `pipeline.py`, `figures.py`, `readme.py` |
| `data/` | OSM snapshot + metadata (`raw/`), LandXML schema (`schema/`), LTA limit values quoted by clause (`criteria/`) |
| `results/` | every table and number the README quotes |
| `exports/` | LandXML, DXF, DGN, set-out and key-point tables |
| `tests/` | pytest suite (runs offline) |
| `scripts/` | `run_all.py`, `mutation_test.py`, `fetch_osm.py` |

## Reproduce

```
python -m venv .venv                     # Python 3.11
.venv\Scripts\activate                   # cmd / PowerShell; Git Bash: source .venv/Scripts/activate; Linux / macOS: source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pytest -q                      # offline, uses the committed files
python scripts/run_all.py                # re-creates results/, exports/, figures/, README.md
python scripts/mutation_test.py          # mutation test of the test suite
python scripts/fetch_osm.py --out-dir tmp   # needs network: a newer OSM snapshot gives different numbers
```

## Licence

Code: MIT (see `LICENSE`); the other rights are in `THIRD_PARTY_NOTICES.md`. Data: OpenStreetMap (c) OpenStreetMap contributors, ODbL; the
fitted alignment, tables, exports and figures are derived from it and carry the same
licence and attribution. The LandXML schema is LandXML.org's. The LTA document is (c) LTA
and is not included; only the individual limit values the calculation uses are quoted, each
with its clause number.
