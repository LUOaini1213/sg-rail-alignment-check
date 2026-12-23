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
| Segment | East West Line, eastbound track, Tuas Link (EW33) to just past Pioneer (EW28): {{j:results/summary.json:segment_km:.2f}} km, {{j:results/summary.json:stations}} stations; viaduct throughout (OSM `bridge={{j:results/segment.json:osm_tags_on_track_ways.bridge.0}}` on every way) |
| Input | {{j:results/segment.json:vertices}} OpenStreetMap vertices (median spacing {{j:results/segment.json:vertex_spacing_median_m:.1f}} m), snapshot {{j:results/segment.json:osm_base_timestamp}} |
| Fitted alignment | {{j:results/fit_summary.json:elements}} elements: {{j:results/fit_summary.json:elements_by_type.line}} tangents, {{j:results/fit_summary.json:elements_by_type.spiral}} clothoids, {{j:results/fit_summary.json:elements_by_type.arc}} circular arcs ({{j:results/summary.json:major_curves}} main curves, {{j:results/summary.json:minor_curves}} small deflections) |
| Fit residual | OSM vertices lie {{j:results/fit_summary.json:vertex_offset_rms_m:.2f}} m RMS from the fitted alignment ({{j:results/summary.json:residual_percentile}}th percentile {{j:results/fit_summary.json:vertex_offset_p95_m:.2f}} m, max {{j:results/fit_summary.json:vertex_offset_max_m:.2f}} m) |
| Radii of the main curves | {{j:results/summary.json:major_radius_min_m:.0f}} - {{j:results/summary.json:major_radius_max_m:.0f}} m. Well determined for {{j:results/summary.json:well_determined_curves}} ({{j:results/summary.json:well_determined_radius_min_m:.0f}} - {{j:results/summary.json:well_determined_radius_max_m:.0f}} m); for {{j:results/summary.json:poorly_determined_curves}} the radius moves by more than {{j:results/summary.json:poorly_determined_rel_pct:.0f}} % (or the curve is lost) with the unknown transition length, a processing choice or the use of the other track |
| Transition lengths | not determinable from OSM: for {{j:results/summary.json:majors_where_no_clothoid_not_rejected}} of {{j:results/summary.json:major_curves}} main curves the data cannot reject "no transition at all", and for {{j:results/summary.json:majors_where_longest_clothoid_not_rejected}} they cannot reject the longest length tried ({{j:results/summary.json:clothoid_grid_max_m:.0f}} m) |
| CDC radius limit | {{j:results/summary.json:majors_below_absolute_minimum}} of {{j:results/summary.json:major_curves}} main curves have a fitted radius below the {{j:results/criteria_used.json:radius_min_m.mainline_aboveground.absolute_minimum}} m absolute minimum that the current CDC sets for new above-ground mainline (cl. 2.2.1.7); for {{j:results/summary.json:majors_robustly_below_absolute_minimum}} ({{j:results/summary.json:majors_robustly_below_absolute_minimum_names}}) that holds over the whole Monte Carlo range, for every transition length the data allow and in every re-fit variant below. The design-check section explains what this does and does not mean |
| Speed by radius | {{j:results/summary.json:speed_radius_desirable_well_min_kmh:.0f}} - {{j:results/summary.json:speed_radius_desirable_well_max_kmh:.0f}} km/h for the well-determined curves with Maximum cant + deficiency. All main curves: {{j:results/summary.json:speed_radius_desirable_min_kmh:.0f}} - {{j:results/summary.json:speed_radius_desirable_max_kmh:.0f}} km/h with Maximum cant + deficiency, {{j:results/summary.json:speed_radius_absolute_min_kmh:.0f}} - {{j:results/summary.json:speed_radius_absolute_max_kmh:.0f}} km/h with the Absolute maximum (concrete track assumed); the upper ends come from curves whose radius is not determined |
| LandXML | {{j:results/summary.json:landxml_elements}} elements, schema-valid: {{j:results/summary.json:landxml_valid:yesno}} ({{j:results/summary.json:landxml_errors}} errors); read back to within {{j:results/summary.json:landxml_readback_max_mm:.3f}} mm |
| Tests | {{j:results/mutation_report.json:tests_collected}} pytest tests; {{j:results/mutation_report.json:mutants_killed}} of {{j:results/mutation_report.json:mutants_total}} deliberate bugs caught (mutation test, below) |

## 1. Data

* **Track:** the Overpass API query, the OSM base timestamp and the SHA-256 of the response
  are stored next to the response in `data/raw/`. The query takes `railway=subway` ways
  without a `service=*` tag (running lines, not sidings or depot tracks), the subway station
  nodes and the platform polygons. The running ways named East West Line are chained by
  shared nodes; OSM's `railway:preferred_direction` tags identify the track used by trains
  towards Pioneer (eastbound), which is analysed. The other track is used as a check.
* **Projection:** WGS84 to SVY21 / Singapore TM (EPSG:3414) with pyproj; PROJ's operation
  ({{j:results/summary.json:proj_operation}}) has a stated accuracy of {{j:results/summary.json:proj_accuracy_m:.0f}} m, which affects absolute
  coordinates, not radii.
* **Design rules:** values from {{j:results/criteria_used.json:document}}, transcribed with
  clause and page in `data/criteria/lta_cdc_a3_ch2.json`. Sources, retrieval dates and hashes
  are in [docs/sources.md](docs/sources.md).

## 2. Reconstruction

1. **Curvature diagram.** The OSM line is resampled, its heading is smoothed with a Gaussian
   (std {{j:results/fit_summary.json:settings.seg_sigma_m:.0f}} m) and differentiated. Stretches turning the same way that deflect
   by at least {{j:results/fit_summary.json:settings.seg_deflection_min_deg:.1f}} degrees become curves; those deflecting at least
   {{j:results/fit_summary.json:settings.major_deflection_deg:.0f}} degrees are *main curves*.
2. **Layout model.** Tangent intersection points (PIs), a radius per curve and a clothoid
   length per main curve define the alignment through the standard unequal-transition
   formulas; tangents, clothoids and arcs are then integrated element by element.
3. **Least squares.** All PIs and the main-curve radii are fitted together to minimise the
   lateral offsets of the OSM vertices (exact projection onto the alignment). The straight
   chords between vertices are not used as data: on a curve a chord lies inside the arc, so
   points taken along it would pull the fit inwards (fitting them is one of the
   sensitivity variants below).
4. **Transition lengths** are chosen per main curve from a grid
   ({{j:results/fit_summary.json:settings.ls_grid_m.0:.0f}} - {{j:results/summary.json:clothoid_grid_max_m:.0f}} m in steps of {{j:results/summary.json:clothoid_grid_step_m:.0f}} m; one length for entry and exit) by re-fitting the curve
   and its neighbours for each length and keeping the lowest sum of squared vertex offsets.
5. **Small deflections** ({{j:results/summary.json:minor_curves_near_station}} of the {{j:results/summary.json:minor_curves}} begin within {{j:results/summary.json:near_station_m:.0f}} m of a station, where the two
   mapped tracks move apart and back) turn by {{j:results/summary.json:minor_deflection_min_deg:.1f}} - {{j:results/summary.json:minor_deflection_max_deg:.1f}} degrees and contain only a few
   vertices, so their radius cannot be identified. They are modelled as plain arcs with an
   **assumed** radius of {{j:results/fit_summary.json:settings.r_minor_assumed_m:.0f}} m (smaller where two curves would otherwise overlap); the
   PIs are fitted.

{{table:curves}}

*Monte Carlo:* {{j:results/fit_summary.json:monte_carlo_runs}} re-fits after adding Gaussian noise of {{j:results/fit_summary.json:monte_carlo_sigma_m:.2f}} m (the residual
standard error: sum of squares over vertices minus fitted parameters) to every OSM vertex,
transition lengths held, started from the baseline solution. {{j:results/fit_summary.json:monte_carlo_converged}} of the {{j:results/fit_summary.json:monte_carlo_runs}} re-fits
converged with elements overlapping by no more than {{j:results/fit_summary.json:settings.overlap_tolerance_mm:.0f}} mm (`results/monte_carlo.csv`, columns
`converged` and `overlap_mm`); so few runs make the range indicative only. *Clothoid lengths not rejected:* grid lengths whose
sum of squared vertex offsets is within the chi-square ({{j:results/summary.json:profile_dof}} dof, {{j:results/summary.json:profile_confidence_pct:.0f}} %) threshold of the best
("+": the interval reaches the end of the grid); lengths whose local re-fit was not accepted
(elements overlapping by more than {{j:results/fit_summary.json:settings.overlap_tolerance_mm:.0f}} mm, or the solver stopping early) are left out. *R over those lengths:* the radius re-fitted
for each of them - radius and transition length trade off against each other, so this range
is usually the wider and more honest uncertainty. Where the fitted radius lies outside that range,
the full re-fit settled in a different local minimum from the local profile: the radius of
that curve is not determined by the data.

![Curvature diagram and residuals](figures/curvature.png)

### How sensitive are the radii?

Change of each main-curve radius (m) when one processing choice is changed; "n/m" = no
matching curve found in that variant.

{{table:sensitivity}}

* Fit choices (smoothing used for segmentation, fitting the densified OSM line instead of the
  vertices, assumed radius of the small curves) move the radii of the well-determined curves
  ({{j:results/summary.json:well_determined_curves}}) by at most {{j:results/summary.json:sensitivity_fit_choices_max_abs_dr_well_m:.1f}} m, and those of {{j:results/summary.json:poorly_determined_curves}} by up to
  {{j:results/summary.json:sensitivity_fit_choices_max_abs_dr_poor_m:.0f}} m.
* The **other track** is a separately drawn OSM line (whether it was traced independently
  is not known); for the well-determined curves its radii differ by {{j:results/summary.json:sensitivity_other_track_dr_min_m:+.1f}} to {{j:results/summary.json:sensitivity_other_track_dr_max_m:+.1f}} m. Part of that is real (the inner and outer
  tracks of a curve differ by the track spacing), the rest is mapping noise.
* Reading the radius off the smoothed curvature diagram without fitting is biased by the
  smoothing: with the heaviest smoothing it is {{j:results/summary.json:plateau.sigma_50.min_m:+.0f}} to {{j:results/summary.json:plateau.sigma_50.max_m:+.0f}} m off the fitted value.

![Transition-length profiles](figures/transitions.png)

## 3. Design check (LTA CDC A3 Chapter 2)

The check compares the reconstructed geometry with the current criteria for *new* works.
The line was built earlier and is not claimed to have been designed to this revision; the
criteria themselves provide for values beyond their limits where justified and accepted by
the Authority (cl. 2.1.2); and the geometry is OSM's, not surveyed. A value outside a limit
here is therefore a question to put to the record drawings, not a finding about the
railway. The track form of the viaduct is not known from OSM: concrete track is assumed
(ballasted-track limits are in `results/design_check.csv`).

* Equilibrium cant D_eq = D + I = {{j:results/criteria_used.json:equilibrium_cant.constant}} V^2/R (cl. 2.2.2.12, {{j:results/criteria_used.json:track_gauge_mm.value}} mm gauge).
* Speed by radius: V = sqrt(R (D_max + I_max) / {{j:results/criteria_used.json:equilibrium_cant.constant}}) with D_max / I_max = {{j:results/criteria_used.json:applied_cant_max_mm.concrete.maximum}} / {{j:results/criteria_used.json:cant_deficiency_plain_line_mm.maximum}} mm (Maximum) or
  {{j:results/criteria_used.json:applied_cant_max_mm.concrete.absolute_maximum}} / {{j:results/criteria_used.json:cant_deficiency_plain_line_mm.absolute_maximum}} mm (Absolute maximum), cl. 2.2.2.13-2.2.2.14. It assumes transitions long enough for that speed.
* The clothoid length that speed needs follows cl. 2.2.3.5-2.2.3.7 (cant gradient, rate of
  change of cant and of cant deficiency); with the longest clothoid the OSM data still allow,
  the speed is re-computed with the applied cant optimised in {{j:results/criteria_used.json:equilibrium_cant.applied_cant_step_mm}} mm steps.

{{table:design}}

Equilibrium cant / cant deficiency (I) or excess (E) in mm with an **assumed** applied cant of
{{j:results/criteria_used.json:applied_cant_max_mm.concrete.maximum}} mm; "(>Max)" / "(>Abs)" mark deficiencies above the Maximum / Absolute maximum:

{{table:cant}}

![Speed each curve would support](figures/speed.png)

**Platforms** (cl. 2.2.1.9: track through platforms straight, curves at least
{{j:results/criteria_used.json:platform_track_straight_clearance_m.value}} m from the platform end), for the stations whose platforms are mapped in OSM:

{{table:platforms}}

The curves next to the platforms are small deflections whose extent depends on the assumed
radius, so this check is indicative only. Joo Koon clears the limit by a few centimetres, much
less than the uncertainty of the fit: read its "yes" as undecided.

## 4. Exports (`exports/`)

| File | Content |
|---|---|
| `ewl_tuas_link_pioneer_eb.xml` | LandXML 1.2 alignment: Line / Spiral (clothoid) / Curve elements with stationing, SVY21 coordinates (northing easting), validated against `data/schema/LandXML-1.2.xsd` |
| `ewl_tuas_link_pioneer_eb.dxf` | DXF (metres): tangents as LINE, arcs as ARC, clothoids as polylines, the OSM line, key points and chainage ticks on separate layers |
| `ewl_tuas_link_pioneer_eb.dgn` | DGN v7 written with GDAL's DGN driver (each element stroked as a line string); read back with GDAL only |
| `ewl_tuas_link_pioneer_eb_setout_20m.csv` | chainage, easting, northing, bearing and curvature every {{j:results/exports.json:setout.step_m:.0f}} m ({{j:results/exports.json:setout.rows}} rows) |
| `ewl_tuas_link_pioneer_eb_keypoints.csv` | TS / SC / CS / ST (or TC / CT) points with coordinates, bearing, radius, clothoid length, speed by radius and assumed cant (not every field that CDC cl. 2.2.5.2 lists: no cant gradient or rates of change) |

Chainages start at zero at the start of the segment; they are not LTA chainages.

## 5. Tests and mutation testing

`pytest` runs {{j:results/mutation_report.json:tests_collected}} tests offline on the committed files (network access is blocked
inside the test session): clothoid integration against the series in CDC Figure 2.1,
PI-layout closure and continuity, projection round trips, the cant arithmetic against hand
calculations, a noise-free synthetic track whose radii and transitions are recovered,
LandXML schema validity plus negative cases the validator must reject, LandXML / DXF / DGN
read-back, re-computation of the results tables, and this README.

`scripts/mutation_test.py` then plants {{j:results/mutation_report.json:mutants_total}} deliberate bugs one at a time in a copy of
the code (each must compile; the unmodified suite must pass first) and re-runs the
{{j:results/mutation_report.json:tests_run_per_mutant}} fast tests (left out: the slow re-fit, and the README-render test, since the README quotes
the report being written). The first round, with the suite as first
written, caught {{j:results/mutation_report_round1.json:mutants_killed}} of {{j:results/mutation_report_round1.json:mutants_total}}; the survivors ({{j:results/mutation_report_round1.json:survivors_text}}) showed real gaps, and the tests
added for them are in `tests/test_round2.py`. The current suite catches {{j:results/mutation_report.json:mutants_killed}} of {{j:results/mutation_report.json:mutants_total}}:

{{table:mutation}}

## Limitations

* OSM is not survey data. The fitted coordinates inherit its unknown absolute error; the
  WGS84-to-SVY21 step adds its own (stated accuracy in docs/sources.md).
* Transition lengths, and the radii of the small deflections, are not determinable from
  this data; speeds that depend on them are bounds, not estimates. Entry and exit
  transitions are given one common length per curve.
* The Monte Carlo only models independent random noise at each vertex, and has only
  {{j:results/fit_summary.json:monte_carlo_runs}} runs, so its percentile range is coarse. Systematic mapping effects (an imagery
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
