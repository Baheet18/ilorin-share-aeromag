# What's under Ilorin? Walking Nigeria's new airborne survey in open Python

*Figure numbers refer to `figures/` in this repository.*

---

## The short version

In 2024 I interpreted a small corner of the Share map sheet for my BSc, using the older national
aeromagnetic survey. Nigeria now has a much sharper airborne survey. I stitched its Ilorin and
Share sheets together in open Python, looked at the magnetics and radiometrics, and compared the
radiometrics with NGSA's published geology map. One honest finding: the new survey file has no
data over the exact box I mapped for my degree, so I can't redo my thesis area with it yet.

## 1. Where this started

My BSc project (Applied Geophysics, University of Ilorin, July 2024, supervised by Dr H.O. Abubakar)
estimated depth to magnetic sources near Bode Saadu, in the north-west corner of sheet 202 Share:
a box about 9 km on a side, 4°30′–4°35′E and 8°55′–9°00′N. I used the older NGSA/Fugro
aeromagnetic data (flown 2003–2010: ~500 m line spacing, ~80 m terrain clearance), processed in
Oasis Montaj, plus two short ground-magnetic profiles.

## 2. The new survey

Under the World Bank-supported MinDiver project, Nigeria flew a high-resolution magnetic and
radiometric survey (2021–23) and handed it to NGSA in 2023. It uses 150 m line spacing and ~50 m
terrain clearance, and the sheets come as 30 m magnetic grids and 35 m radiometric (K, eTh, eU)
grids in WGS84 / UTM 31N. NGSA distributes it by 1:100 000 sheet. I used sheets **223 Ilorin** and
**202 Share**. Ilorin city sits almost exactly on the line between them (8.50°N), which is why I
needed both.

One thing to know up front: the magnetic grid NGSA released is already a *gradient-enhanced
residual*, not raw total field. That's why it looks so sharp straight out of the file (fig01).

## 3. What I did

- **Stitched the two sheets** (fig01, fig05). Both were cut from the same NGSA mosaic, so the
  grid nodes line up exactly and no cell has data in both sheets. The join is a plain union, with no
  resampling, averaging or levelling. Across the seam, cell-to-cell differences are about the same as
  they are a few hundred metres away, and there's no step.
- **Enhanced the magnetics with filters that work near the equator** (fig02, fig03, fig06): first
  vertical derivative, analytic signal, tilt derivative, and 1 km / 3 km upward continuation.
- **Didn't use reduction to the pole (RTP)** (fig07). At Ilorin the field inclination is only
  about −8°. RTP becomes unstable at that latitude: it amplifies noise and smears anomalies into
  north–south streaks. My RTP test did exactly that, so I kept it only as a documented failed
  experiment. Analytic signal and tilt don't depend on that division, so they're the safer choices
  here.
- **Made a K–eTh–eU ternary map** (fig04), with Copernicus terrain alongside.

All of it is one script (`ilorin_tour.py`) using Harmonica, xarray and matplotlib.

## 4. The hole where my thesis was

The north-west quarter of the Share sheet, roughly 4.50–4.75°E and 8.75–9.00°N, is **empty in the
NGSA file**: no magnetic or radiometric values at all. That's about 14 % of the stitched area,
shown grey on every map. I left it empty instead of filling it in.

My BSc box falls **entirely inside that hole** (fig08, fig10): about 93 000 magnetic cells and
68 000 radiometric cells, none with data. The nearest new-survey data is about 18 km from the box.

I don't know *why* that block is empty. The file only shows that there's no data there. It may not
have been flown, or it may have been flown and left out of this release. My ground-magnetic base
station (around 4.75°E, 8.96°N) sits right at the eastern edge of the hole, but my aeromagnetic
window doesn't.

So the new survey **cannot** redo my thesis window yet. My BSc results for that box (ISPI depths of
roughly 70–110 m) still rest only on the older survey.

## 5. Radiometrics vs the published geology

Before saying anything about rock types from the ternary, I checked it against NGSA's own geology.

**Map used:** NGSA, *Geological and Mineral Resources Map of Kwara State, Nigeria* (2022 print,
downloaded from ngsa.gov.ng). It's a state compilation at about 1:600 000. NGSA's 1:100 000 geology
sheets for Share and Ilorin are listed as published, but I couldn't find copies online.

**How I lined it up:** The map's lat/long tick marks are stored as vectors in the PDF, so I fitted
the map frame to 32 graticule ticks. The residual error is about 70 m on average and 120 m at worst.
The geology itself is a raster image with pixels about 230 m across. Adding the unknown datum and
how generalised a state map is, I treat any mapped contact as uncertain to **±1 km**. As a check,
sliding the geology a few kilometres in any direction doesn't improve the fit to the radiometrics,
so there's no obvious offset.

**What I see** (fig11 side by side, fig12 values per unit, fig13 consistency map):

- **Clear agreement where the geology is simple.** The Nupe sandstone in the north-east of the
  Share sheet has the lowest potassium of any unit and looks dark on the ternary. The schist belt in
  the south-east of the Ilorin sheet has low potassium but the highest thorium and uranium, and the
  cyan–green band on the ternary follows it. The mapped granite bodies north-west and east of
  Ilorin mostly sit on potassium-rich (red) ground.
- **Ambiguous over the gneiss–migmatite basement,** which covers most of the area. Migmatite looks
  granite-like in K–Th–U, and the banded gneisses look schist-like. At this map scale, radiometrics
  alone can't tell that unit apart from its neighbours. That points to a mixed map unit, not a wrong
  map.
- **Only about 4 % of the area clearly disagrees,** in small scattered patches. These are most
  likely map generalisation (the ternary shows much more folded NE–SW detail than a 1:600 000 map
  can), river alluvium and lateritic soil cover, or alignment error. I'm not reading anything into
  them.

Overall, radiometric signatures best match the mapped rock group in about 40 % of the area I could
test, against about 23 % expected by chance. That's a reasonable consistency check, not a
validation of either map.

On that geology map my thesis window is mapped as **migmatite**. There's still no new radiometric
data inside it to compare.

## 6. What this is *not*

- **Not a discovery.** The strong NE–SW fabric around Ilorin and the ring-shaped magnetic low near
  Ila-Orangun (labelled "Q (Issa et al. 2019)" on my maps) were already described by Issa et al.
  (2019). Depth to basement under Ilorin has already been published several times. The new sheet
  223 data has already been processed in published work too, including a combined magnetic and
  radiometric study.
- **No mineral targets.** Official prospectivity work for this region already exists (NGSA/Beak
  MinDiver D6 report). I'm showing structure and open methods only.
- **Not a reinterpretation of the grey block.** I don't interpret anything along its edges, where
  filtering artefacts appear.

What's new here is narrower and, I think, still useful: an open, reproducible stitch of Ilorin and
Share, an honest picture of where the new data does and doesn't exist (including over my own
thesis area), a clear reason for not using RTP at this latitude, and a scale-aware check of the
radiometrics against NGSA's geology.

## 7. Suggested figure order

1. fig08: the stitched TMI with my BSc window in the grey hole (the personal hook)
2. fig03: the tilt-derivative hero map of where the data exists
3. fig11: ternary vs NGSA geology, side by side
4. fig07: the failed RTP, as a short "why I didn't" aside
5. Optional: fig12 / fig13 for readers who want the numbers

## Credits

Data: Nigerian Geological Survey Agency (NGSA), MinDiver high-resolution airborne survey
(World Bank-supported), sheets 223 Ilorin and 202 Share. Geology: NGSA, Geological and Mineral
Resources Map of Kwara State (2022). DEM: Copernicus GLO-30 (© DLR/Airbus, ESA/EU). Processing:
open Python (Harmonica, xarray, verde). Raw NGSA grids are not redistributed. Download them from
NGSA.
