# %% [markdown]
# # NGSA "Geological and Mineral Resources Map of Kwara State" -> UTM 31N raster on the radiometric grid
# Source: NGSA (2022 print; ArcMap 10.2 vector PDF) downloaded from
# https://ngsa.gov.ng/wp-content/uploads/2024/08/Kwara-State-Mineral-Resources-Map-2022.pdf
# The PDF keeps every geological unit as ONE vector compound path (even-odd fill) with a unique colour.
# Here we: (1) read those paths from an SVG export (pdftocairo -svg), (2) georeference page
# coordinates with an affine fit to the 20' graticule ticks on the neatline, (3) rasterise the units
# onto the 35 m radiometric grid (UTM 31N). Local use only; do not redistribute the derived raster.

# %% Imports and paths
import os, re, json, subprocess
from pathlib import Path
import numpy as np, xarray as xr, pyproj
from scipy.optimize import least_squares
from rasterio import features
from rasterio.transform import from_origin

HERE = Path(__file__).resolve().parent
SRC = Path(os.environ.get("GEOLOGY_SRC", HERE / "geology_src"))
PDF = Path(os.environ.get("GEOLOGY_PDF", SRC / "Kwara-State-Mineral-Resources-Map-2022.pdf"))
SVG = SRC / "kwara.svg"
OUTD = Path(os.environ.get("PROCESSED_DIR", HERE / "data")) / "geology"
OUTD.mkdir(parents=True, exist_ok=True)
if not SVG.exists():
    subprocess.run(["pdftocairo", "-svg", str(PDF), str(SVG)], check=True)
body = SVG.read_text().split("</defs>", 1)[1]
paths = re.findall(r"<path ([^>]*)/>", body)

# %% Legend: swatch colour (0-255 RGB) -> code, name, group (read off the map's EXPLANATIONS)
LEGEND = [  # in legend order; colours verified against the rendered legend
    ((237, 255, 100), "Al", "River alluvium", "Sediments"),
    ((122, 222, 176), "NSS", "Nupe sandstone", "Sediments"),
    ((240, 157, 171), "OGd", "Biotite and biotite hornblende granodiorite", "Older Granitoids"),
    ((204, 204, 204), "OSq", "Hornblende syenite", "Older Granitoids"),
    ((246, 200, 212), "OGf", "Fine grained biotite granite", "Older Granitoids"),
    ((231, 118, 87), "OGh", "Hornblende biotite granite", "Older Granitoids"),
    ((255, 156, 48), "OGm", "Medium to coarse grained biotite and hornblende granite", "Older Granitoids"),
    ((234, 123, 127), "OGp", "Porphyritic granite (porphyroblastic)", "Older Granitoids"),
    ((231, 113, 87), "OGu", "Porphyritic granite including migmatitic gneiss", "Older Granitoids"),
    ((195, 110, 41), "E", "Gabbro and quartz gabbro", "Older Granitoids"),
    ((238, 255, 69), "Qs", "Flaggy quartzite with biotite gneiss", "Meta-sediments / meta-volcanics"),
    ((82, 207, 89), "m", "Marble", "Meta-sediments / meta-volcanics"),
    ((115, 222, 255), "Sa", "Amphibolite", "Meta-sediments / meta-volcanics"),
    ((158, 186, 229), "Sf", "Fine grained flaggy quartz biotite gneiss", "Meta-sediments / meta-volcanics"),
    ((120, 195, 216), "Su", "Undifferentiated schist", "Meta-sediments / meta-volcanics"),
    ((224, 187, 117), "bS", "Garnetiferous gneiss and schist", "Gneiss-Migmatite Complex"),
    ((224, 213, 119), "M", "Migmatite", "Gneiss-Migmatite Complex"),
    ((224, 195, 119), "MG", "Migmatitic gneiss", "Gneiss-Migmatite Complex"),
    ((218, 161, 3), "Gb", "Banded gneiss", "Gneiss-Migmatite Complex"),
    ((219, 177, 48), "OPg", "Porphyroblastic gneiss", "Gneiss-Migmatite Complex"),
    ((230, 180, 1), "MaG", "Augen (porphyroblastic) gneiss", "Gneiss-Migmatite Complex"),
    ((234, 182, 78), "GG", "Granite gneiss", "Gneiss-Migmatite Complex"),
    ((240, 255, 135), "qS", "Silicified quartz including quartz vein", "Quartz veins"),
]
col2leg = {c: i + 1 for i, (c, *_r) in enumerate(LEGEND)}   # raster value = legend index + 1 (0 = unmapped)

def parse_d(d):
    toks = re.findall(r"[MLCZ]|-?[\d.]+", d); rings, cur, cmd, i = [], [], None, 0
    while i < len(toks):
        t = toks[i]
        if t in "MLCZ":
            if t in "MZ" and cur: rings.append(cur); cur = []
            cmd = t; i += 1; continue
        if cmd in ("M", "L"): cur.append((float(toks[i]), float(toks[i + 1]))); i += 2
        else: cur.append((float(toks[i + 4]), float(toks[i + 5]))); i += 6   # Bezier -> end point (sub-0.1 pt)
    if cur: rings.append(cur)
    return rings

def mat(p):
    m = re.search(r'transform="matrix\(([^)]+)\)"', p)
    return [float(v) for v in m.group(1).split(",")] if m else [1, 0, 0, 1, 0, 0]

# %% Graticule ticks -> affine (page x, y) <-> (lon, lat)
segs = []
for p in paths:
    if "stroke=" not in p: continue
    a, b, c, dd, e, ff = mat(p)
    for r in parse_d(re.search(r' d="([^"]+)"', p).group(1)):
        q = [(a * x + c * y + e, b * x + dd * y + ff) for x, y in r]
        segs += [(q[k], q[k + 1]) for k in range(len(q) - 1)]
FRAME_X0, FRAME_X1, FRAME_Y0, FRAME_Y1 = 86.84, 1949.25, 47.6, 1215.62     # inner neatline (from the long frame lines)
obs = []   # (kind, value_deg, x, y)
for (x0, y0), (x1, y1) in segs:
    L = np.hypot(x1 - x0, y1 - y0)
    if L > 8 or L < 3: continue
    if abs(x1 - x0) < 0.01 and (min(y0, y1) < FRAME_Y0 + 1 and max(y0, y1) > FRAME_Y0 - 8 or
                                max(y0, y1) > FRAME_Y1 - 1 and min(y0, y1) < FRAME_Y1 + 8) and FRAME_X0 < x0 < FRAME_X1:
        yy = FRAME_Y0 if y0 < 600 else FRAME_Y1
        obs.append(("lon", None, x0, yy))
    if abs(y1 - y0) < 0.01 and (abs(min(x0, x1) - FRAME_X0) < 6 or abs(max(x0, x1) - FRAME_X1) < 6) and FRAME_Y0 < y0 < FRAME_Y1:
        xx = FRAME_X0 if x0 < 1000 else FRAME_X1
        obs.append(("lat", None, xx, y0))
# assign the nominal 20' value from a rough scale (label-based fit: 525 pt/deg)
obs = sorted({(k, round(x, 2), round(y, 2)) for k, _, x, y in obs})
ticks = []
for k, x, y in obs:
    v = (x + 1343.49) / 525.03 if k == "lon" else (5394.40 - y) / 525.14
    ticks.append((k, round(v * 3) / 3, x, y))
ticks = np.array([(0 if k == "lon" else 1, v, x, y) for k, v, x, y in ticks])
def model(pp, lon, lat):  # affine lon/lat -> page
    return pp[0] + pp[1] * lon + pp[2] * lat, pp[3] + pp[4] * lon + pp[5] * lat
def resid(z):
    pp, unknown = z[:6], z[6:]
    out = []
    for (k, v, x, y), u in zip(ticks, unknown):
        lon, lat = (v, u) if k == 0 else (u, v)
        X, Y = model(pp, lon, lat); out += [X - x, Y - y]
    return np.array(out)
u0 = [(5394.40 - y) / 525.14 if k == 0 else (x + 1343.49) / 525.03 for k, v, x, y in ticks]
z0 = np.r_[-1343.49, 525.03, 0, 5394.40, 0, -525.14, u0]
fit = least_squares(resid, z0)
PP = fit.x[:6]; res = resid(fit.x).reshape(-1, 2)
rms_pt = float(np.sqrt((res ** 2).sum(1).mean())); max_pt = float(np.abs(res).max())
pt_m = 110_600 / abs(PP[5])                                     # metres per point (N-S)
print(f"ticks used: {len(ticks)}  affine: {PP.round(4)}  RMS {rms_pt:.2f} pt ({rms_pt*pt_m:.0f} m), max {max_pt:.2f} pt ({max_pt*pt_m:.0f} m)")
print(f"approx. print scale: 1:{pt_m/0.0003528:,.0f}")
A = np.array([[PP[1], PP[2]], [PP[4], PP[5]]]); Ainv = np.linalg.inv(A)
def page_to_ll(x, y):
    d = np.vstack([np.asarray(x) - PP[0], np.asarray(y) - PP[3]]); lo, la = Ainv @ d; return lo, la

# %% The map body is NOT vector: it is 4 embedded lossless PNG strips (1682 px wide, 1.107 pt/px).
# Rebuild the page-aligned map image from the strips (each strip is stored bottom-up -> flip),
# placed with the image matrices found in the SVG export.
from PIL import Image
uses = re.findall(r'<use xlink:href="#source-(\d+)" transform="matrix\(([^)]+)\)"/>', SVG.read_text())
imgs = {i: (int(w), int(h)) for i, w, h in re.findall(r'<image id="source-(\d+)" x="0" y="0" width="(\d+)" height="(\d+)"', SVG.read_text())}
IMGDIR = SRC / "kwimg"
if not IMGDIR.exists():
    IMGDIR.mkdir(); subprocess.run(["pdfimages", "-png", str(PDF), str(IMGDIR / "i")], check=True)
strip_files = sorted(IMGDIR.glob("i-00[1-4].png"))           # the four 1682-px map strips, in PDF order
strip_mats = []
seen = set()
for sid, m in uses:
    w, h = imgs[sid]
    if w == 1682 and sid not in seen:
        seen.add(sid); strip_mats.append([float(v) for v in m.split(",")])
X0, PX = strip_mats[0][4], strip_mats[0][0]                     # page x of column 0, pt per pixel (x)
PY = -strip_mats[0][3]                                          # pt per pixel (y)
Y0 = min(mm[5] - Image.open(f).size[1] * PY for mm, f in zip(strip_mats, strip_files))
nrow = int(round((max(mm[5] for mm in strip_mats) - Y0) / PY))
page_img = np.full((nrow, 1682, 3), 255, dtype=np.uint8)
for mm, f in zip(strip_mats, strip_files):
    a = np.array(Image.open(f).convert("RGB"))[::-1]            # flip: stored bottom-up
    r0 = int(round((mm[5] - a.shape[0] * PY - Y0) / PY))
    page_img[r0:r0 + a.shape[0]] = a
print(f"map image {page_img.shape}, origin x={X0:.2f} y={Y0:.2f} pt, pixel {PX:.4f} x {PY:.4f} pt "
      f"(≈{PX*pt_m:.0f} m on the ground)")

# colour -> legend code; everything else (lines, labels, symbols, white = outside Kwara) = 0
code_img = np.zeros(page_img.shape[:2], dtype="uint8")
for i, (c, *_r) in enumerate(LEGEND):
    code_img[np.all(page_img == np.array(c, dtype=np.uint8), axis=2)] = i + 1
white = np.all(page_img == 255, axis=2)
# fill thin line / label / symbol pixels (not white) from the nearest legend-coloured pixel, max 3 px (~0.7 km)
import scipy.ndimage as ndi
dist, (ri, ci) = ndi.distance_transform_edt(code_img == 0, return_indices=True)
fill = (code_img == 0) & ~white & (dist <= 3)
filled_frac = fill.sum() / max((code_img > 0).sum(), 1)
code_img[fill] = code_img[ri[fill], ci[fill]]
print(f"line/symbol pixels filled from nearest unit: {100*filled_frac:.1f} % of mapped pixels")

# %% Sample onto the 35 m radiometric grid (UTM 31N): grid cell -> lon/lat -> page -> map pixel (nearest)
K = xr.open_dataarray(Path(os.environ.get("PROCESSED_DIR", HERE / "data")) / "ilorin_share_POTASSIUM_merged.nc")
EE, NN = np.meshgrid(K.easting.values, K.northing.values)
to_ll = pyproj.Transformer.from_crs("EPSG:32631", "EPSG:4326", always_xy=True)
lon, lat = to_ll.transform(EE, NN)
px, py = model(PP, lon, lat)
col = np.floor((px - X0) / PX).astype(int); row = np.floor((py - Y0) / PY).astype(int)
ok = (col >= 0) & (col < code_img.shape[1]) & (row >= 0) & (row < code_img.shape[0])
geo = np.zeros(EE.shape, dtype="uint8"); geo[ok] = code_img[row[ok], col[ok]]
G = xr.DataArray(geo, coords=K.coords, dims=K.dims, name="ngsa_kwara_geology_code")
G.attrs = {"crs": "EPSG:32631", "source": "NGSA Geological and Mineral Resources Map of Kwara State (2022 print PDF)",
           "legend": json.dumps({i + 1: [c, n, g] for i, (_, c, n, g) in enumerate(LEGEND)}),
           "georef_rms_m": rms_pt * pt_m, "note": "0 = not mapped (outside Kwara State on source map, or label). Local use only."}
G.to_netcdf(OUTD / "kwara_geology_on_rad35m.nc")
used = {LEGEND[i - 1][1]: int((geo == i).sum()) for i in np.unique(geo) if i}
meta = dict(affine_lonlat_to_page=PP.tolist(), ticks=len(ticks), rms_pt=rms_pt, max_pt=max_pt, m_per_pt=pt_m,
            map_pixel_pt=[PX, PY], map_pixel_m=PX * pt_m, filled_line_frac=float(filled_frac),
            cells_per_unit=used, legend=[[c, n, g] for _, c, n, g in LEGEND])
(OUTD / "georef_meta.json").write_text(json.dumps(meta, indent=1))
print("cells per unit inside grid:", used)
print("unmapped share of grid: %.1f %%" % (100 * (geo == 0).mean()))
