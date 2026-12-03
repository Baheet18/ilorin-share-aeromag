# Methods notes — Ilorin and Share high-resolution airborne survey

Open-code processing of the NGSA/MinDiver high-resolution airborne magnetic and radiometric
survey over Ilorin, stitching NGSA 1:100 000 sheets **223 (Ilorin)** and **202 (Share)**.
This is a methods record for the maps and writeup in this repository, not a journal paper.
Nothing here is presented as a new discovery; see "What is already published".

## Scripts and figures

- `ilorin_tour.py` — the main workflow as a commented, cell-structured script (`# %%`).
  `ilorin_tour.ipynb` is the same code as a Jupyter notebook.
- `thesis_window.py` — rebuilds the 2024 BSc map window from its geographic bounds and
  overlays it on the stitched TMI and tilt maps (fig08–fig10).
- `geology_extract.py` — georeferences NGSA's Kwara State geology map onto the 35 m
  radiometric grid. The source PDF and the derived raster stay local (not in this repo).
- `geology_compare.py` — compares the K–eTh–eU grids with that geology (fig11–fig13).

Derived NetCDF grids, Copernicus DEM tiles and the georeferenced geology raster are written
to `data/` when the scripts are run. They are gitignored and are **not redistributed**.

| Figure | What it shows |
|---|---|
| `fig01_tmi_stitched.png` | Stitched residual TMI |
| `fig02_enhancements.png` | First vertical derivative, analytic signal, tilt derivative, 1 km upward continuation |
| `fig03_tilt_hero.png` | Overview map: tilt derivative after a 400 m low-pass |
| `fig04_ternary_dem.png` | K–eTh–eU ternary and Copernicus DEM terrain |
| `fig05_seam_check.png` | Documentation of the 8.50°N join |
| `fig06_upward_continuation.png` | 1 km, 3 km, and TMI minus the 3 km regional |
| `fig07_rtp_failed_experiment.png` | Reduction-to-the-pole attempt, kept as a **failed experiment** and not used |
| `fig08_tmi_bsc2024_window.png` | Stitched TMI with the 2024 BSc window in the no-data block |
| `fig09_tilt_bsc2024_window.png` | Tilt derivative with the same window |
| `fig10_nw_gap_zoom_bsc2024.png` | Zoom on the north-west of sheet 202 |
| `fig11_ternary_vs_ngsa_geology.png` | Ternary with NGSA contacts, beside the published geology |
| `fig12_radiometrics_by_mapped_unit.png` | K / eTh / eU values per mapped unit (cells more than 1 km from a contact) |
| `fig13_radiometric_geology_consistency.png` | Consistency check against the published geology. Red patches are **not discoveries**. |

## Data source and credit

- Airborne magnetic and gamma-ray spectrometric grids: **Nigerian Geological Survey Agency (NGSA)**,
  high-resolution survey acquired under the **MinDiver** project (Mineral Sector Support for
  Economic Diversification, Federal Ministry of Mines and Steel Development, **World Bank**-financed).
  Survey specification quoted in the MinDiver D6 report: **150 m line spacing, nominal 50 m terrain
  clearance, 30 m grid resolution**. (Previous national coverage: Fugro 2009, 500 m lines, 80 m
  clearance, 125 m grid.)
- Grid lineage from the `.grd.xml` metadata: the TMI sheets were clipped by NGSA (Oasis montaj
  GRIDMASK, Oct 2024) from a mosaic named `MINDIVER_TMI_GradEnhanced`, reprojected to UTM 31N
  (Sep 2024). So the TMI is a **gradient-enhanced** residual grid, not raw total field; that is
  why it already looks sharpened (fig01).
- DEM: Copernicus DEM GLO-30, © DLR e.V. 2010–2014 and © Airbus Defence and Space GmbH 2014–2018,
  provided under COPERNICUS by the European Union and ESA (tiles N08E004, N08E005).
- Suggested credit line: *"Data: NGSA / MinDiver high-resolution airborne survey
  (World Bank-supported). Open processing in Python (Harmonica). DEM: Copernicus GLO-30."*

## CRS, grids and units

| grid | sheet 223 | sheet 202 | merged |
|---|---|---|---|
| TMI (nT), 30 m | 1852×1844, E 665130–720420, N 884610–940140 | 1852×1839, E 665010–720150, N 939900–995430 | **3695×1848**, E 665010–720420, N 884610–995430 |
| K (%), eTh (ppm), eU (ppm), 35 m | 1587×1581, E 665140–720440, N 884625–940135 | 1587×1576, E 665035–720160, N 939925–995435 | **3167×1584**, E 665035–720440, N 884625–995435 |

- CRS: WGS 84 / UTM zone 31N (**EPSG:32631**), confirmed in every `.grd.xml`
  (`wellknown_epsg="32631"`, CM 3°E, k=0.9996). Coordinates above are cell centres.
- Radiometric grids are 35 m (not 30 m). Units are assumed standard: K in %, eTh and eU in ppm
  (equivalent); the Geosoft headers do not store units, so numbers should be confirmed before
  being quoted as calibrated concentrations.
- Geographic coverage of the merge: ≈ 4.50–5.00°E, 8.00–9.00°N. Ilorin (≈ 8.50°N, 4.55°E)
  lies on the 223/202 boundary.
- **Data gaps (left as no-data, not interpolated on maps):**
  1. The **north-west quarter of sheet 202 (≈ 4.50–4.75°E, 8.75–9.00°N) is empty** in the
     sheet-202 files for all four channels (~26 % of that sheet; 13.6 % of the merged grid).
     The cells are dummy values in the NGSA file, not a loading error. The file does not state
     why (it may lie outside the delivered survey block, or it may have been flown and left
     out of this release).
  2. A small masked patch (~3 km across) about 4–5 km NNE of the Ilorin marker (≈ 4.57°E,
     8.54°N), on all channels. The file does not document a cause.
- Geomagnetic field (IGRF-13 via `ppigrf`, ~2022, 0.25 km): inclination ≈ −9.0° (8.25°N) to
  −7.7° (8.75°N), declination ≈ −1.0°, total field ≈ 33 300 nT. Filters use I = −8.4°, D = −1.0°.

## How the stitch was done

1. Both sheets are loaded with `harmonica.load_oasis_montaj_grid` (reads the compressed Geosoft
   grids; GDAL was not used).
2. Checks: same cell size; grid nodes co-registered (origin offsets are whole multiples of the
   cell size), so **no resampling** is needed.
3. Overlap: the sheets share a 9-row (TMI, 240 m) / 7-row (radiometrics, 210 m) band around
   8.50°N, because the 8.50°N parallel is a slightly tilted line in UTM. Inside that band
   **no cell is valid in both files** and every cell is valid in one of them: NGSA cut both
   sheets from one mosaic with complementary polygons. So the merge is a plain union
   (`xarray.combine_first`) with no averaging, feathering or level adjustment.
4. Seam test (fig05): for the 1835 vertically adjacent cell pairs that straddle the join, median
   |ΔTMI| = 1.10 nT (p95 7.4 nT) vs 0.96 nT (p95 6.3 nT) for the same columns 0.3–0.9 km away.
   Slightly higher but no level step; N–S profiles and the first vertical derivative show no
   seam line. Radiometric row-to-row differences at the join equal those away from it
   (K 0.051 vs 0.051 %; eTh 0.30 vs 0.30 ppm; eU 0.14 vs 0.14 ppm).
5. **Possible inherited edge inside sheet 202 (not from this stitch):** the ternary / eTh map
   shows a straight N–S colour break near E ≈ 715.6 km (≈ 4.95°E) between roughly N 960–975 km
   (≈ 8.68–8.82°N), with a matching E–W break near N ≈ 970 km. E–W eTh gradients along that
   column are about three times typical. It could be a geological contact or a survey-block /
   levelling join in the NGSA mosaic. It is unresolved, and is not interpreted here.

## Processing

- FFT preparation: no-data filled by nearest neighbour then smoothed inside the gaps, mean
  removed, 15 % reflect padding with a cosine taper; results re-masked afterwards. **Within
  about 2–3 km of the big north-west no-data block, FFT products (especially 3 km upward
  continuation) carry fill artefacts** — for example the strong low along the south edge of
  the gap in fig06 is partly artificial. Features hugging that edge are not interpreted.
- Derivatives: 150 m Gaussian low-pass (about the line spacing) before the first vertical
  derivative (FFT) and horizontal derivatives (finite differences). Analytic signal = total
  gradient amplitude √(dx²+dy²+dz²). Tilt = atan(dz / |∇h|). The overview map uses a 400 m
  low-pass for legibility.
- Upward continuation: 1 km and 3 km; residual = TMI − UC 3 km.
- Ternary: linear 2–98 % stretch per channel, K→red, eTh→green, eU→blue.

### Why analytic signal and tilt, not reduction to the pole (RTP)

At Ilorin the field inclination is only about −8°. RTP divides by a term that goes to ~0 for
wavenumbers aligned with magnetic north–south when inclination is low, so it amplifies noise
and smears anomalies into N–S streaks. The RTP test (fig07, I = −8.4°, D = −1.0°) does exactly
that: strong N–S stripes and a p2–p98 range about 5.9× that of the input TMI. **It is a failed
experiment and is not used.** Analytic-signal amplitude is much less dependent on field
direction, and tilt, first vertical derivative and upward continuation do not require pole
reduction, so they are the safer low-latitude products. (Published Ilorin studies have used
reduction to the equator, RTE, instead — a possible later comparison.) At low latitude the
tilt zero-contour still only approximately tracks source edges; anomalies remain somewhat
shifted or asymmetric.

## What is already published

These results should be described as consistent with earlier work, not as new findings.

- **NE–SW fabric / lineaments** along gneiss–migmatite–quartzite/schist contacts around Ilorin
  were already described from aeromagnetic data by Balogun (2019):
  Balogun, O. B. (2019). Tectonic and structural analysis of the Migmatite–Gneiss–Quartzite
  complex of Ilorin area from aeromagnetic data. NRIAG Journal of Astronomy and Geophysics,
  8(1), 22–33. doi:10.1080/20909977.2019.1615795
- **Ring-like magnetic low "Q"** (Balogun 2019) at ≈ 699 039 E / 892 747 N (UTM 31N), near
  Ila-Orangun, with no surface expression. The maps in this repository show a clear circular
  low at that location and label it "Q (Balogun 2019)". It is Balogun's Q, not a new feature.
  This writeup uses the published location and the abstract; it does not add a new interpretation
  of Q.
- **Depth to basement / source depths under Ilorin are already published**, including:
  - Balogun (2019) (spectral, ≈0.43–0.47 km over the western two-thirds of their area).
  - *Aeromagnetic perspectives on basement morphology and depth beneath Ilorin metropolis,
    Southwestern Nigeria*, DUJOPAS (sheet 223). https://www.ajol.info/index.php/dujopas/article/view/309399
  - *Estimation of the magnetic depth … over Ilorin*, Trans. NAMP (sheet 223).
    https://nampjournals.org.ng/index.php/tnamp/article/view/280
  - *2-D spectral inversion and 3-D Euler deconvolution … Ilorin*, Nigerian J. Applied Physics.
    https://njap.nipngr.org/index.php/njap/article/view/89
  - *Impacts of Euler deconvolution on potential field gradients … high resolution aeromagnetic
    data of Ilorin (sheet 223)*, J. NAMP 72. https://doi.org/10.60787/jnamp.vol72no.662
    High-resolution sheet 223 has already been processed in Oasis montaj. The angle here is
    open code, a stitch with sheet 202, and an honest account of coverage — not a first look
    at the data.
- A combined magnetic and radiometric study of sheet 223 already exists: *Assessment of
  mineralization potential of areas represented on Ilorin Sheet 223 … from aeromagnetic and
  aeroradiometric analyses*, J. Mining & Geology 59(2), https://doi.org/10.66922/jmg.v59n2.002
- Official prospectivity work for the region already exists (NGSA / MinDiver D6 report).
  This project does not pick mineral targets.

## 2024 BSc thesis window

- Window: 4°30′–4°35′E, 8°55′–9°00′N, from the July 2024 University of Ilorin BSc maps
  ("part of Share area, sheet 202", near Bode Saadu). Those maps used WGS84 / UTM 32N from
  the older NGSA/Fugro grids. The box is rebuilt from its geographic bounds in UTM 31N with
  pyproj (`thesis_window.py`).
- UTM 31N corners: SW 664 926.6 E / 985 973.8 N; SE 674 091.4 / 986 012.0;
  NE 674 051.7 / 995 228.5; NW 664 889.0 / 995 189.9.
  (UTM 32N, for cross-checking the old maps: SW 4 786.2 / 988 658.0; SE 13 974.5 / 988 546.9;
  NE 14 085.6 / 997 786.3; NW 4 899.5 / 997 898.4 — eastings far below 166 000 because 4.5°E is
  about 4.5° west of zone 32's central meridian.)
- The window lies entirely inside the sheet-202 no-data block: 92 980 TMI cell centres and
  68 129 cells per radiometric channel fall inside the box, **none with data**. The nearest
  valid new-survey cell is 18.4 km away. The box's west edge (4.50°E) sits about 0.1 km west
  of the sheet grid's west edge.
- Figures: fig08 (TMI + box), fig09 (tilt + box), fig10 (zoom on the north-west of sheet 202).
  No values are interpolated into the gap.
- A ground-magnetic base station from that BSc work (≈ 4.750°E, 8.956°N) sits on mapped
  medium–coarse biotite-hornblende granite (OGm) at the eastern edge of the no-data block
  (nearest new TMI cell ≈ 30 m away). Edge cells are unreliable for filtered products.

## Radiometrics vs published geology

Scripts: `geology_extract.py` (source map → 35 m UTM 31N raster) and `geology_compare.py`
(fig11–fig13). Derived rasters stay in local `data/geology/` and are not redistributed.

### Source used

- **NGSA, *Geological and Mineral Resources Map of Kwara State, Nigeria*** (2022 print; ArcMap
  10.2 PDF, "Published by the Authority of the Federal Republic of Nigeria"). Downloaded from
  https://ngsa.gov.ng/wp-content/uploads/2024/08/Kwara-State-Mineral-Resources-Map-2022.pdf
  Print scale ≈ **1:600 000** (525 pt per degree): a state compilation, not a 1:100 000 sheet map.
- Coverage of the grid: 92.6 % of cells with radiometric data fall on a mapped unit. Unmapped
  cells are outside Kwara State on that map (a strip along the south edge of sheet 223, on the
  Osun State side) plus label specks. Neighbouring state maps from the same NGSA page were
  not merged (different editions and legends).

### Sources not used

- NGSA 1:100 000 geological sheets **202 Share** and **223 Ilorin** are listed as published
  in NGSA's sheet list, but they were not available as downloads. If a copy can be obtained,
  the comparison should be redone at that scale.
- The 1:2 000 000 Geological Map of Nigeria is far too coarse for this grid.
- Published paper figures were not used for georeferencing (a lower-quality fit than the
  NGSA vector-framed PDF).

### How it was georeferenced

- The PDF frame, graticule ticks and labels are vector; the geology itself is four embedded
  lossless PNG strips (1682 px wide, 1.107 pt/px ≈ **233 m per map pixel**), stored bottom-up
  and flipped on read.
- Affine fit of page (x, y) ↔ (lon, lat) to **32 tick marks** on the inner neatline (every 20′,
  2°40′–6°E, 8°20′–10°N): **RMS 0.33 pt ≈ 70 m, max 0.59 pt ≈ 123 m**. Equal scale in x and y
  and vertical meridians imply a geographic lat/lon layout, so an affine is the right model.
  The datum is not stated on the sheet (WGS84 assumed; if Minna, a shift of about 0.1–0.2 km
  is possible).
- Map colours were matched to the 23 legend swatches; thin line, label and symbol pixels
  (14 % of mapped pixels) were filled from the nearest unit pixel within 3 px (≤ 0.7 km).
  Each 35 m cell centre is mapped lon/lat → page → nearest map pixel.
- Independent check: shifting the geology ±3 km and maximising how well units explain K, eTh
  and eU does not improve the fit, so there is no obvious systematic offset.
- Combined with drafting and generalisation on a ~1:600 000 compilation, mapped contacts are
  treated as uncertain to **±1 km**. Cells within 1 km of a mapped contact are flagged
  "uncertain" in fig13 and excluded from fig12.

### What agrees and what does not (map scale; no new geology claimed)

- **Clearest agreement:**
  - **Nupe sandstone** (north-east corner of sheet 202): lowest K of any unit (median 0.22 % K,
    7.9 ppm eTh, 1.2 ppm eU), dark in the ternary; 79 % of interior cells best fit "sediments".
  - **Undifferentiated schist belt (Su)**, south-east of sheet 223: low K (0.45 %) with the
    highest eTh/eU (16.5 / 3.8 ppm). The cyan–green NE–SW band in the ternary follows the
    mapped belt; 82 % best fit.
  - **Older granitoids**: fine-grained biotite granite (OGf) has the highest K (median 2.5 %);
    mapped granite bodies north-west and east of Ilorin sit on potassium-rich (red) areas;
    57 % best fit.
- **Ambiguous over most of the area:** the **Gneiss–Migmatite Complex** covers most of the
  grid and is radiometrically mixed: migmatite (M) looks granitoid-like (K 1.76 %),
  banded/migmatitic gneiss (Gb, MG) look schist-like (K ≈ 0.5–0.6 %, eTh ≈ 10–11 ppm).
  Only 25 % of interior gneiss cells best fit their group; 72 % are "ambiguous". That points
  to a mixed map unit at 1:600 000, and to radiometrics alone being unable to separate it —
  not to a wrong map.
- **Clear misfits are small:** 4 % of tested interior cells, in scattered patches. Likely
  causes include map generalisation (the ternary shows far more NE–SW and folded detail than
  a 1:600 000 map can), alluvium and lateritic regolith, vegetation or moisture, and
  georeference error. These patches are not interpreted as new geology.
- Overall: best-fit agreement is 40 % of tested interior cells, against 23 % expected by
  chance; 30 % of tested cells are within 1 km of a mapped contact.
- On the Kwara map the thesis window falls almost entirely on **migmatite (M, 99.8 %)**, but
  there is **no new-survey radiometric data** there, so nothing is compared inside it.

fig13 is a nearest-group consistency check (pooled covariance, equal priors, on σ 250 m-smoothed
log K, eTh and eU, trained on the same map). It is **not a prediction or a new geological map**.
Red patches on fig13 are not discoveries.

## Limitations

- The geology comparison is at state-map scale. A 1:100 000 sheet comparison is still open.
- No reduction-to-the-equator comparison yet; no formal uncertainty or edge-effect mask
  beyond the visual caveat around the north-west gap.
- Radiometric units are assumed (% / ppm) and should be confirmed with NGSA.
- The overview tilt map is still visually busy; a stronger low-pass, or a TMI plus analytic
  signal combination, may be clearer for some uses.
