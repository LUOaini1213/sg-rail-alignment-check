# Sources

Every external input and every design rule used by the code, with where it came from, and
at the end what could not be verified. Times are UTC unless marked SGT (UTC+8). "Retrieved"
is when this repository's copy or reading was made.

## 1. Track geometry - OpenStreetMap

| Item | Value |
|---|---|
| Source | OpenStreetMap, through the Overpass API |
| Endpoint | <https://overpass-api.de/api/interpreter> |
| Query | stored verbatim in `data/raw/osm_ewl_tuas.meta.json` (`railway=subway` ways without `service=*`, `railway=station` + `station=subway` nodes, platform ways, in the box 1.312,103.630 - 1.346,103.705) |
| OSM base timestamp | 2026-11-08T19:27:05Z (from the response) |
| Retrieved | 2026-11-08T19:28:16Z (2026-11-09 03:28 SGT) |
| File | `data/raw/osm_ewl_tuas.json`, 59,315 bytes, SHA-256 `1683d0ca58cc5d551ce6820f215a3ddcf5fef2c03548b896c4a5ad5242c046e4` |
| Licence | Open Database Licence (ODbL) 1.0, (c) OpenStreetMap contributors - <https://www.openstreetmap.org/copyright>. The extract is redistributed here under that licence; results, exports and figures derived from it carry the attribution and the same licence. |
| Tags relied on | `railway=subway`, `name` (East West Line), `railway:preferred_direction` (direction of travel), `ref` / `name` of station nodes, `railway=platform` polygons, `bridge` (reported); `gauge=1435` is reported but not used |

OSM geometry is volunteer-traced (mostly from aerial imagery). It is not survey data and has
no stated accuracy.

## 2. Design rules - LTA Civil Design Criteria

| Item | Value |
|---|---|
| Document | Land Transport Authority, *Civil Design Criteria for Civil & Structural Works*, E/GD/09/106/A3, Dec 2025, Chapter 2 Track Alignment |
| URL | <https://www.lta.gov.sg/content/dam/ltagov/industry_innovations/industry_matters/development_construction_resources/pdf/TransportInfrastructure/civil_standards/pdf/EGD09106A3-Overall.pdf> |
| Listed on | LTA page "Transport Infrastructure Design Criteria and Specifications" (<https://www.lta.gov.sg/content/ltagov/en/industry_innovations/industry_matters/development_construction_specifications_resources/Transport_Infrastructure_Design_Criteria_and_Specifications.html>, page dated 17 September 2026) |
| Retrieved | 2026-11-09 SGT (2026-11-08T19:08Z) |
| PDF | 9,192,841 bytes, SHA-256 `abcc359f788a6a4841836df215fb952ee99d19e5220beaf1c4d1df461e3c916f` |
| Rights | (c) LTA. LTA's website terms (<https://www.lta.gov.sg/content/ltagov/en/terms-of-use.html>, read 2026-11-10) do not allow its contents to be reproduced without written permission, and the document is not under the Singapore Open Data Licence. **The PDF, its text, tables and figures are therefore not in this repository.** Only the individual limit values that the calculation uses are quoted (`data/criteria/lta_cdc_a3_ch2.json`), each with clause number and PDF page, so they can be checked against the original, which is the authoritative text. |

Clauses used (Chapter 2 sheets 1-10 are PDF pages 31-40):

| Clause | PDF page | Used for |
|---|---|---|
| 2.1.2 | 31 | order of preference of desirable / minimum / maximum values; values beyond the limits need justification and the Authority's acceptance (cited in the README, not used in the calculation) |
| 2.2.1.1 | 31 | track gauge 1435 mm (the cant formula is for this gauge) |
| 2.2.1.2 | 31 | above ground, the horizontal alignment is the line midway between the gauge points - the line the OSM centreline is compared with |
| 2.2.1.7 | 32 | radius limits for mainline above ground: minimum 500 m, absolute minimum 400 m |
| 2.2.1.9 | 32 | track through platforms straight; curves and transitions start at least 20 m from the platform end |
| 2.2.1.11 | 33 | length of a circular curve: desirable 0.40 V, minimum 0.25 V, absolute minimum 20 m (V = operating speed, km/h) |
| 2.2.2.12 | 34 | equilibrium cant D_eq = D + I = 11.82 V^2 / R (mm, km/h, m); D_eq rounded to whole mm, applied cant in 5 mm steps |
| 2.2.2.13 | 34 | applied cant: concrete track 125 mm maximum / 150 mm absolute maximum; ballasted track 110 / 125 mm |
| 2.2.2.14 | 35 | cant deficiency on plain line: 100 mm maximum, 110 mm absolute maximum; lateral acceleration a_q = I g / s with s = 1500 mm, g = 9.81 m/s^2 |
| 2.2.2.16 | 35 | operating speed taken as about 10 km/h below the permissible speed |
| 2.2.3.2 | 36 | a transition is required where the cant deficiency reaches 30 mm |
| 2.2.3.3 and Figure 2.1 | 37 | transitions are clothoids; the X / Y series is used as an independent test of the numerical integration |
| 2.2.3.4 | 37 | shift estimate L^2 / 24R (reported per curve) |
| 2.2.3.5 | 38 | cant gradient no steeper than 1:500 |
| 2.2.3.6 | 38 | rate of change of cant 35 mm/s maximum / 50 mm/s absolute maximum; of cant deficiency 35 / 55 mm/s |
| 2.2.3.7 | 38 | limiting transition length: desirable max(8VD/1000, VD/(35 x 3.6), VI/(35 x 3.6)); minimum max(5VD/1000, VD/(50 x 3.6), VI/(55 x 3.6)); absolute minimum 20 m |
| 2.2.4.2 | 40 | chainages to three decimals |
| 2.2.5.2 | 40 | coordinates to four decimals; fields of the key-point table (cant gradient and rates of change are listed in the clause but not in this table) |

The criteria apply to the design of new MRT works. The section studied is an existing line;
it is not claimed to have been designed to this revision.

Earlier revisions were opened only to see whether the above-ground mainline radius limits
changed (they read the same in cl. 2.2.1.7 of each):

* E/GD/09/106/A1, Feb 2010 - <https://www.lta.gov.sg/content/dam/ltagov/industry_innovations/industry_matters/development_construction_resources/civil_standards/pdf/DC_EGD09106A1_Overall.pdf>, SHA-256 `308ea0a80341ad62d470f105c83f8ec6ce5248ca54791f857ecc6ecdce95123f`. Retrieved 2026-11-09 SGT.
* E/GD/09/106/A2, Sep 2019 - <https://www.lta.gov.sg/content/dam/ltagov/industry_innovations/industry_matters/development_construction_resources/pdf/TransportInfrastructure/civil_standards/pdf/EGD09106A2_Overall.pdf>, SHA-256 `ea4f1f6a3271706e8f3035c8b3831c766422a67358c494da0df244fd1f91eacb`. Retrieved 2026-11-09 SGT.

## 3. LandXML 1.2 schema

| Item | Value |
|---|---|
| URL | <http://www.landxml.org/schema/LandXML-1.2/LandXML-1.2.xsd> (the site is served over plain HTTP) |
| Retrieved | 2026-11-08T19:21:13Z |
| File | `data/schema/LandXML-1.2.xsd`, 225,951 bytes, SHA-256 `f4f732341970a923943f94592a3fde0838534515d564a699761e85420fad4d77`, header "Date Posted: 7/29/2008" |
| Licence | none stated in the file or on the home page; LandXML.org (<http://www.landxml.org/>, read 2026-11-09) describes LandXML as a non-proprietary data standard. Included unmodified so the tests can validate offline; not covered by this repository's MIT licence. |
| Facts used | points are "northing easting"; Line(Start, End); Curve(Start, Center, End, PI; `rot` cw/ccw); Spiral(Start, PI, End; `length`, `radiusStart`, `radiusEnd`, `rot`, `spiType="clothoid"`; an infinite radius is written `INF`); horizontal directions are anticlockwise from north (Units documentation in the schema) |

## 4. Coordinate reference system

| Item | Value |
|---|---|
| Target CRS | EPSG:3414, SVY21 / Singapore TM - <https://epsg.org/crs_3414/SVY21-Singapore-TM.html> |
| Implementation | pyproj 3.7.2 / PROJ 9.5.1, operation "Inverse of SVY21 to WGS 84 (1)" + Singapore Transverse Mercator, stated accuracy 1 m. Radii and other relative geometry are not affected by a datum shift of this size; absolute coordinates carry it on top of the OSM error. |

## 5. Software used for the exports

* DXF: written and read back with ezdxf 1.4.5 (<https://ezdxf.readthedocs.io/>), DXF R2013, units metres.
* DGN v7: GDAL 3.12.4 DGN driver (<https://gdal.org/en/stable/drivers/vector/dgn.html>) through pyogrio 0.13.0.
* LandXML: written by this code, validated with lxml 6.1.3 against the schema above.

## 6. Not verified

* The geometry was not compared with LTA drawings, survey or any other record of the line.
  OSM's positional accuracy in this area is unknown.
* The limit values were typed in from the PDF once, by one person. A test re-checks the
  arithmetic built on them, not the typing; the clause and page are given for re-checking.
* Whether the 2025 criteria resemble the criteria this line was designed to is not known.
  Its track form, applied cant, design speed and speed restrictions are not in the data used.
* The exports were read back only with open-source libraries (lxml, ezdxf, GDAL). They were
  not opened in any commercial rail or CAD design package.
* PROJ's 1 m accuracy figure for the WGS84 - SVY21 step is PROJ's statement, not tested here.
* The LandXML schema file has no licence statement; its redistribution here rests on
  LandXML.org describing the standard as non-proprietary.
