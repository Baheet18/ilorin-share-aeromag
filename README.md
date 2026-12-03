# What's under Ilorin? Open processing of Nigeria's new airborne survey (sheets 223 Ilorin + 202 Share)

In 2024 I mapped a small box near Bode Saadu, on the Share sheet, for my BSc, using Nigeria's older national aeromagnetic survey. The country now has a much sharper airborne magnetic and radiometric survey (NGSA / MinDiver, 2021–23). I stitched the Ilorin and Share sheets of that new survey in open Python, made low-latitude magnetic maps and a potassium–thorium–uranium image, and compared the radiometrics with NGSA's published Kwara State geology map.

One honest finding sits at the centre of this work: **my thesis window lies entirely inside a no-data block in the new survey file.** The nearest new measurements start about 18 km to the south and east. This is not a redo of that BSc project. It is a careful look at Ilorin and Share where the new data actually exists, plus a clear picture of the gap.

**Read the article on Medium:** [A geophysicist walks Nigeria's new national airborne survey](https://baheet.medium.com/a-geophysicist-walks-nigerias-new-national-airborne-survey-e84bbdb7122a)

The longer writeup is in [`WRITEUP.md`](WRITEUP.md). Processing notes, seam tests and literature already on the shelf are in [`METHODS.md`](METHODS.md).

![Stitched residual TMI of sheets 223 Ilorin and 202 Share, with the 2024 BSc window marked inside the grey no-data block in the north-west](figures/fig08_tmi_bsc2024_window.png)

*Fig. 8 — Stitched residual total magnetic intensity (sheets 223 + 202). The pink box is my 2024 BSc window (4°30′–4°35′E, 8°55′–9°00′N). It sits entirely in the grey hole: the new file has no magnetic or radiometric data there, and nothing was filled in.*

![Tilt-derivative overview of the Ilorin–Share stitch](figures/fig03_tilt_hero.png)

*Fig. 3 — Tilt derivative (after a 400 m low-pass) over the area the new survey actually covers. Grey is no-data, including the north-west hole on sheet 202. The ring-shaped low labelled Q was already described by Balogun (2019).*

![Radiometric ternary beside the published NGSA Kwara State geology map](figures/fig11_ternary_vs_ngsa_geology.png)

*Fig. 11 — Left: K–eTh–eU ternary with mapped contacts from NGSA's Kwara State geology map (2022). Right: that geology map on the same grid. Contacts on this state-scale compilation are treated as uncertain to about ±1 km.*

## The short story

- I already interpreted that Bode Saadu box for a 2024 BSc in Applied Geophysics at the University of Ilorin, on the older (~2009, 500 m line spacing) NGSA/Fugro survey.
- Nigeria's new high-resolution survey (150 m lines, ~50 m clearance; 30 m magnetic / 35 m radiometric grids) is released by NGSA as 1:100 000 sheets. Ilorin sits on the join, so I used **sheet 223 Ilorin** and **sheet 202 Share**.
- I stitched the two sheets in open Python with no resampling or levelling — they were already cut from the same mosaic — and checked the 8.50°N seam (fig05).
- I did **not** use reduction to the pole. At Ilorin the field inclination is only about −8.4°, and a standard RTP filter falls apart this close to the equator (see fig07 below).
- I then compared the radiometric ternary with NGSA's 2022 Kwara State geology map. The Nupe sandstone, the south-east schist belt and most mapped granites line up reasonably; the gneiss–migmatite that covers most of the area cannot be separated from its neighbours at this map scale. About 4 % of the tested area clearly disagrees, in scattered patches that I am not treating as anything new.

## Methods, in brief

The TMI NGSA released is already a gradient-enhanced residual, which is why fig01 looks sharp straight out of the file. Enhancements that behave at low latitude — first vertical derivative, analytic signal, tilt derivative, and 1 km / 3 km upward continuation — are in fig02 and fig06. FFT products are re-masked after filling; I do not interpret features hugging the edge of the big north-west gap, where fill artefacts appear.

The geology comparison uses the 2022 Kwara State map, georeferenced to its 20′ graticule ticks (RMS about 70 m). The map itself is a ~1:600 000 compilation (pixels about 230 m), so I treat contacts as good to about a kilometre. NGSA's 1:100 000 geology sheets for Share and Ilorin are listed as published but I could not find copies online; the comparison should be redone if those sheets can be obtained.

Full parameters, seam statistics and caveats are in [`METHODS.md`](METHODS.md).

## How to get the data

**Raw NGSA grids are not in this repository** and are subject to NGSA terms. Download them yourself:

1. Magnetic and radiometric grids for **sheet 223 (Ilorin)** and **sheet 202 (Share)** from NGSA:
   [New High Resolution Airborne Magnetic Data (SW)](https://ngsa.gov.ng/new-high-resolution-airborne-magnetic-data-sw/)
2. After unzipping, you should have folders named `Sheet_223_Ilorin` and `Sheet_202_Share`, each with `Aeromagnetic_Data/` and `Radiometric_Data/` (files such as `223_TMI.grd`, `202_POTASSIUM.grd`, and the matching `.gi` / `.xml` sidecars). Point `DATA_DIR` at the parent of those two sheet folders.
3. Geology PDF, if you want to rerun the comparison:
   [Kwara State Mineral Resources Map 2022](https://ngsa.gov.ng/wp-content/uploads/2024/08/Kwara-State-Mineral-Resources-Map-2022.pdf).
   Place it in a local `geology_src/` folder (also gitignored).
4. Optional terrain: Copernicus GLO-30 tiles N08E004 and N08E005, saved under `data/` as `cop30_N08_E004.tif` and `cop30_N08_E005.tif`. The scripts skip the DEM if those files are absent.

## How to run

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

export DATA_DIR=/path/to/parent-of-Sheet_223_Ilorin-and-Sheet_202_Share
python ilorin_tour.py          # stitch, enhance, write fig01–fig07 and data/*.nc
python thesis_window.py        # fig08–fig10 (needs the merged grids from the previous step)

# optional geology comparison
mkdir -p geology_src
# copy the Kwara 2022 PDF into geology_src/
python geology_extract.py      # needs poppler-utils (pdftocairo, pdfimages)
python geology_compare.py      # fig11–fig13
```

The same workflow as `ilorin_tour.py` is in `ilorin_tour.ipynb`. You can also set `OUT_DIR` and `PROCESSED_DIR` (defaults: the repo root and `./data`). `GEOLOGY_SRC` / `GEOLOGY_PDF` override the geology input path.

## Figures

All thirteen published figures are in [`figures/`](figures/). A suggested reading order is fig08, fig03, fig11, then fig07, with fig12 and fig13 for readers who want the numbers.

| Figure | Caption |
|---|---|
| [fig01](figures/fig01_tmi_stitched.png) | Stitched residual TMI, sheets 223 + 202. Grey is no-data in the official file. |
| [fig02](figures/fig02_enhancements.png) | Low-latitude enhancements: first vertical derivative, analytic signal, tilt, 1 km upward continuation. |
| [fig03](figures/fig03_tilt_hero.png) | Tilt-derivative overview of where the new survey has data. |
| [fig04](figures/fig04_ternary_dem.png) | K–eTh–eU ternary and Copernicus GLO-30 terrain. |
| [fig05](figures/fig05_seam_check.png) | Seam check across the 8.50°N join between the two sheets. |
| [fig06](figures/fig06_upward_continuation.png) | 1 km and 3 km upward continuation, and TMI minus the 3 km regional. |
| [fig07](figures/fig07_rtp_failed_experiment.png) | **Failed RTP experiment, not used.** A standard reduction-to-the-pole at I ≈ −8.4°, D ≈ −1.0° produces N–S streaking and inflated amplitudes. It is kept only to show why RTP was left out. |
| [fig08](figures/fig08_tmi_bsc2024_window.png) | Stitched TMI with my 2024 BSc window inside the no-data block. |
| [fig09](figures/fig09_tilt_bsc2024_window.png) | The same window on the tilt derivative. |
| [fig10](figures/fig10_nw_gap_zoom_bsc2024.png) | Zoom on the north-west of sheet 202: the window, the hole, and the nearest new data. |
| [fig11](figures/fig11_ternary_vs_ngsa_geology.png) | Radiometric ternary beside NGSA's published Kwara geology, with contacts overlaid. |
| [fig12](figures/fig12_radiometrics_by_mapped_unit.png) | K, eTh and eU by mapped unit, using only cells more than 1 km from a contact. |
| [fig13](figures/fig13_radiometric_geology_consistency.png) | Consistency of the radiometrics with the published geology. **Red patches are not discoveries** — they are small, scattered disagreements with a ~1:600 000 compiled map, and can come from map scale, soil cover, or alignment error. |

![Failed reduction-to-the-pole experiment beside the input TMI](figures/fig07_rtp_failed_experiment.png)

*Fig. 7 — Failed RTP experiment, not used in the rest of this work. Left is the input TMI; right is RTP at I = −8.4°, D = −1.0°. The right-hand panel is unstable: note the N–S streaking and the much larger colour range.*

## What this is not

- **Not a discovery.** The strong NE–SW fabric around Ilorin and the ring-shaped magnetic low near Ila-Orangun (labelled "Q (Balogun 2019)" on the maps) were already described by Balogun (2019). Depth to basement under Ilorin has already been published several times. A combined magnetic and radiometric study of sheet 223 already exists ([doi:10.66922/jmg.v59n2.002](https://doi.org/10.66922/jmg.v59n2.002)).
- **No mineral targets.** Official prospectivity work for this region already exists. I am showing structure, coverage and open methods only.
- **Not a reinterpretation of the grey block**, and not a redo of my thesis window. There is still no new-survey data inside that box.

What is offered here is narrower: an open, reproducible stitch of Ilorin and Share, an honest map of where the new data does and does not exist, a clear reason for not using RTP at this latitude, and a scale-aware check of the radiometrics against NGSA's geology.

## Corrections

3 Dec 2026: the 2019 NRIAG paper was previously misattributed to “Issa et al.”; it is by O. B. Balogun.


## Credits

- Airborne survey data: Nigerian Geological Survey Agency (NGSA), MinDiver high-resolution airborne survey (World Bank-supported Mineral Sector Support for Economic Diversification), sheets 223 Ilorin and 202 Share.
- Geology: NGSA, *Geological and Mineral Resources Map of Kwara State, Nigeria* (2022).
- DEM: Copernicus GLO-30 (© DLR/Airbus, ESA/EU).
- Processing libraries: [Harmonica](https://www.fatiando.org/harmonica/), [xarray](https://xarray.dev/), [Verde](https://www.fatiando.org/verde/).

## License

The code in this repository is released under the [MIT License](LICENSE).

The figures are licensed [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), with data credit to NGSA (and Copernicus for the DEM, where used). Please cite this repository and the data sources above if you reuse them.

**Raw NGSA magnetic and radiometric data are not redistributed here** and remain subject to NGSA terms. Download the sheets from NGSA. Derived grids written to `data/` when you run the scripts are for local use only.

---

Baheet Adeniji, BSc Applied Geophysics, University of Ilorin (2024), X [@baheet_](https://x.com/baheet_)
