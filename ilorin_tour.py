# %% [markdown]
# # What's under Ilorin? — an open-code tour of the NGSA/MinDiver high-resolution survey
#
# Stitches NGSA 1:100k sheets 223 (Ilorin) and 202 (Share),
# then makes low-latitude-appropriate magnetic enhancements and a K–eTh–eU ternary map.
#
# Data: Nigerian Geological Survey Agency (NGSA), MinDiver project (World Bank-supported
# Mineral Sector Support for Economic Diversification). Raw grids are NOT redistributed here;
# download the sheets from NGSA and point DATA_DIR at them.
#
# Run:  python ilorin_tour.py      (writes figures/ and data/*.nc)
# Set DATA_DIR to the folder that contains Sheet_223_Ilorin and Sheet_202_Share
# (default: ./data/ngsa). Optional: OUT_DIR, PROCESSED_DIR.

# %% Imports and paths
import os
import warnings
from pathlib import Path

import numpy as np
import xarray as xr
import harmonica as hm
import pyproj
import scipy.ndimage as ndi
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.colors import LightSource, Normalize
from matplotlib.patches import Polygon as MplPolygon, FancyArrow, Rectangle

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
# Raw NGSA sheet folders live here (Sheet_223_Ilorin, Sheet_202_Share). Override with DATA_DIR.
DATA_DIR = Path(os.environ.get("DATA_DIR", ROOT / "data" / "ngsa"))
OUT = Path(os.environ.get("OUT_DIR", ROOT))
FIG = OUT / "figures"; FIG.mkdir(exist_ok=True)
DAT = Path(os.environ.get("PROCESSED_DIR", OUT / "data")); DAT.mkdir(exist_ok=True)

SHEETS = {"223": "Sheet_223_Ilorin", "202": "Sheet_202_Share"}
CHANNELS = {  # name : (sub-folder, units)
    "TMI": ("Aeromagnetic_Data", "nT"),
    "POTASSIUM": ("Radiometric_Data", "%"),
    "eTHORIUM": ("Radiometric_Data", "ppm"),
    "eURANIUM": ("Radiometric_Data", "ppm"),
}
CRS_UTM = "EPSG:32631"   # WGS 84 / UTM zone 31N (confirmed from the .grd.xml metadata)
CREDIT = ("Data: NGSA / MinDiver high-resolution airborne survey (World Bank-supported), sheets 223 Ilorin + 202 Share. "
          "Processing: open Python (Harmonica). WGS84 / UTM 31N.")

to_utm = pyproj.Transformer.from_crs("EPSG:4326", CRS_UTM, always_xy=True)
ILORIN = to_utm.transform(4.55, 8.50)              # approx. city centre (lon, lat)
BALOGUN_Q = (699039.0, 892747.0)                      # ring-like low "Q", Balogun (2019) (UTM 31N)

# Geomagnetic field at the survey (IGRF-13 via ppigrf, ~2022, 8.5N 4.75E): I ≈ -8.4°, D ≈ -1.0°.
INC, DEC = -8.4, -1.0

# %% 1. Load and stitch the two sheets
def load(sheet, ch):
    sub, _ = CHANNELS[ch]
    path = DATA_DIR / SHEETS[sheet] / sub / f"{sheet}_{ch}.grd"
    if not path.exists():
        raise FileNotFoundError(
            f"NGSA grid not found: {path}\n"
            "Download sheets 223 (Ilorin) and 202 (Share) from NGSA and set DATA_DIR "
            "to the folder that contains Sheet_223_Ilorin and Sheet_202_Share."
        )
    g = hm.load_oasis_montaj_grid(path)
    # round coordinates so float noise cannot break alignment between sheets
    return g.assign_coords(easting=np.round(g.easting.values, 3), northing=np.round(g.northing.values, 3))

def stitch(ch):
    a, b = load("223", ch), load("202", ch)
    da, db = float(a.easting[1] - a.easting[0]), float(b.easting[1] - b.easting[0])
    assert da == db, "cell sizes differ"
    # both sheets were clipped from ONE MinDiver mosaic, so their nodes must be co-registered
    assert ((a.easting.values[0] - b.easting.values[0]) / da) % 1 == 0
    assert ((a.northing.values[0] - b.northing.values[0]) / da) % 1 == 0
    # check the overlap band: where both sheets are valid, values must agree
    ov_a = a.sel(northing=slice(b.northing.min(), a.northing.max()))
    ov_b = b.sel(northing=slice(b.northing.min(), a.northing.max()))
    ov_a, ov_b = xr.align(ov_a, ov_b, join="inner")
    both = np.isfinite(ov_a.values) & np.isfinite(ov_b.values)
    either = np.isfinite(ov_a.values) | np.isfinite(ov_b.values)
    diff = np.abs(ov_a.values - ov_b.values)[both]
    info = dict(channel=ch, cell=da, overlap_rows=ov_a.shape[0], overlap_cells=ov_a.size,
                both_valid=int(both.sum()), union_valid=int(either.sum()),
                max_abs_diff=float(diff.max()) if diff.size else None)
    merged = a.combine_first(b)                   # 223 wins where both exist (none do, see info)
    src = xr.where(np.isfinite(a.reindex_like(merged)), 1, xr.where(np.isfinite(b.reindex_like(merged)), 2, 0))
    merged.attrs = {"units": CHANNELS[ch][1], "crs": CRS_UTM}
    return merged, src, info

grids, stitch_info = {}, []
for ch in CHANNELS:
    m, src, info = stitch(ch)
    grids[ch] = m
    if ch == "TMI":
        source_map = src
    stitch_info.append(info)
    m.to_netcdf(DAT / f"ilorin_share_{ch}_merged.nc")
    print(f"{ch}: shape={m.shape}, E {float(m.easting.min()):.0f}-{float(m.easting.max()):.0f}, "
          f"N {float(m.northing.min()):.0f}-{float(m.northing.max()):.0f}, NaN={np.isnan(m.values).mean()*100:.1f}%  {info}")

tmi = grids["TMI"]

# %% 2. Prepare TMI for FFT filters: fill gaps smoothly + pad (then re-mask afterwards)
def fill_and_pad(g, pad_frac=0.15):
    v = g.values.copy()
    mask = np.isnan(v)
    idx = ndi.distance_transform_edt(mask, return_distances=False, return_indices=True)
    f = v[tuple(idx)]                               # nearest-neighbour fill
    for _ in range(5):                              # smooth only the filled area to kill streaks
        sm = ndi.gaussian_filter(f, 25)
        f[mask] = sm[mask]
    f = f - np.nanmean(v)
    ny, nx = f.shape
    py, px = int(ny * pad_frac), int(nx * pad_frac)
    f = np.pad(f, ((py, py), (px, px)), mode="reflect")
    taper = np.outer(np.hanning(2 * py + 1)[:py].tolist() + [1] * ny + np.hanning(2 * py + 1)[-py:].tolist(),
                     np.hanning(2 * px + 1)[:px].tolist() + [1] * nx + np.hanning(2 * px + 1)[-px:].tolist())
    f = f * taper                                    # cosine taper to zero at the outer edge
    d = float(g.easting[1] - g.easting[0])
    e = np.concatenate([g.easting.values[0] - d * np.arange(px, 0, -1), g.easting.values,
                        g.easting.values[-1] + d * np.arange(1, px + 1)])
    n = np.concatenate([g.northing.values[0] - d * np.arange(py, 0, -1), g.northing.values,
                        g.northing.values[-1] + d * np.arange(1, py + 1)])
    return xr.DataArray(f, coords={"northing": n, "easting": e}, dims=("northing", "easting")), mask, (py, px)

def unpad(g, mask, pads):
    py, px = pads
    out = g.isel(northing=slice(py, -py), easting=slice(px, -px)).copy()
    out.values[mask] = np.nan
    return out

tmi_p, tmi_mask, pads = fill_and_pad(tmi)
# mild low-pass (150 m) before derivatives: 30 m cells on ~100+ m line spacing make raw 1VD noisy
tmi_lp = hm.gaussian_lowpass(tmi_p, wavelength=150)

# %% 3. Enhancements suited to low magnetic latitude (no RTP)
dz = hm.derivative_upward(tmi_lp)                              # first vertical derivative, nT/m
dx = hm.derivative_easting(tmi_lp, method="finite-diff")
dy = hm.derivative_northing(tmi_lp, method="finite-diff")
thd = np.sqrt(dx ** 2 + dy ** 2)
asig = np.sqrt(dx ** 2 + dy ** 2 + dz ** 2)                    # analytic signal / total gradient amplitude
tilt = np.degrees(np.arctan2(dz, thd))                         # tilt derivative (Miller & Singh 1994)
uc1 = hm.upward_continuation(tmi_p, height_displacement=1000)  # 1 km upward continuation
uc3 = hm.upward_continuation(tmi_p, height_displacement=3000)  # 3 km
# a smoother tilt (400 m low-pass) for the overview/hero map, so regional fabric is legible
tmi_lp4 = hm.gaussian_lowpass(tmi_p, wavelength=400)
dz4 = hm.derivative_upward(tmi_lp4)
thd4 = np.sqrt(hm.derivative_easting(tmi_lp4) ** 2 + hm.derivative_northing(tmi_lp4) ** 2)
tilt400 = np.degrees(np.arctan2(dz4, thd4))
prod = {k: unpad(v, tmi_mask, pads) for k, v in
        dict(dz=dz, asig=asig, tilt=tilt, tilt400=tilt400, uc1=uc1, uc3=uc3, thd=thd).items()}
prod["uc1"] += float(np.nanmean(tmi.values)); prod["uc3"] += float(np.nanmean(tmi.values))
prod["resid3"] = tmi - prod["uc3"]                              # TMI minus 3 km regional
for k in ["dz", "asig", "tilt", "uc1", "uc3"]:
    prod[k].to_netcdf(DAT / f"ilorin_share_TMI_{k}.nc")

# RTP experiment (expected to fail at I ≈ -8°; kept only as a documented negative result)
try:
    rtp = unpad(hm.reduction_to_pole(tmi_lp, inclination=INC, declination=DEC), tmi_mask, pads)
    rtp += float(np.nanmean(tmi.values))
except Exception as exc:  # noqa
    rtp = None; print("RTP failed:", exc)

# %% 4. DEM (Copernicus GLO-30) resampled onto the magnetic grid, for hillshade
dem = None
try:
    import rasterio
    from rasterio.merge import merge as rmerge
    from rasterio.warp import reproject, Resampling
    from rasterio.transform import from_origin
    srcs = [rasterio.open(p) for p in sorted(DAT.glob("cop30_N08_E00*.tif"))]
    mosaic, mtrans = rmerge(srcs)
    d = 30.0
    dst = np.full(tmi.shape, np.nan, dtype="float32")
    dst_t = from_origin(float(tmi.easting[0]) - d / 2, float(tmi.northing[-1]) + d / 2, d, d)
    tmp = np.full(tmi.shape, np.nan, dtype="float32")
    reproject(mosaic[0], tmp, src_transform=mtrans, src_crs=srcs[0].crs, dst_transform=dst_t,
              dst_crs=CRS_UTM, resampling=Resampling.bilinear, dst_nodata=np.nan)
    dem = xr.DataArray(tmp[::-1], coords=tmi.coords, dims=tmi.dims)   # flip to south-up rows
except Exception as exc:  # noqa
    print("DEM skipped:", exc)

# %% 5. Map furniture
KM = 1000.0
def utm_extent(g):
    d = float(g.easting[1] - g.easting[0])
    return [float(g.easting[0]) - d / 2, float(g.easting[-1]) + d / 2,
            float(g.northing[0]) - d / 2, float(g.northing[-1]) + d / 2]

to_ll = pyproj.Transformer.from_crs(CRS_UTM, "EPSG:4326", always_xy=True)

def furniture(ax, g, title, seam=True, q=True, scalebar=True, graticule=True, label_ll=True):
    ext = utm_extent(g)
    ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3]); ax.set_aspect("equal")
    ax.set_facecolor("#d9d9d9")
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v/KM:.0f}"))
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v/KM:.0f}"))
    ax.tick_params(labelsize=7)
    ax.set_xlabel("Easting, km (UTM 31N)", fontsize=7); ax.set_ylabel("Northing, km", fontsize=7)
    halo = [pe.withStroke(linewidth=2.2, foreground="white")]
    if graticule:
        for lon in [4.5, 4.75, 5.0]:
            lat = np.linspace(7.95, 9.05, 50); x, y = to_utm.transform(np.full_like(lat, lon), lat)
            ax.plot(x, y, color="k", lw=0.4, ls=":", alpha=0.6)
            if label_ll:
                xt, _ = to_utm.transform(lon, 8.98)
                ax.text(xt, ext[3] - 900, f"{lon:.2f}°E", fontsize=6, ha="center", va="top", path_effects=halo)
        for lat in [8.0, 8.25, 8.5, 8.75, 9.0]:
            lon = np.linspace(4.45, 5.05, 50); x, y = to_utm.transform(lon, np.full_like(lon, lat))
            is_seam = seam and lat == 8.5
            ax.plot(x, y, color="k", lw=1.1 if is_seam else 0.4, ls="--" if is_seam else ":",
                    alpha=0.9 if is_seam else 0.6)
            if label_ll:
                _, yt = to_utm.transform(4.505, lat)
                ax.text(ext[0] + 600, yt + 350, f"{lat:.2f}°N", fontsize=6, ha="left", va="bottom", path_effects=halo)
        if seam:
            x, y = to_utm.transform(4.99, 8.5)
            ax.text(x, y + 500, "sheet 202 (Share) ↑\nsheet 223 (Ilorin) ↓", fontsize=6, ha="right",
                    va="bottom", path_effects=halo, linespacing=1.4)
    ax.plot(*ILORIN, marker="*", ms=11, mfc="gold", mec="k", mew=0.8, zorder=5)
    ax.text(ILORIN[0] + 1200, ILORIN[1] - 1500, "Ilorin", fontsize=8, weight="bold", path_effects=halo, zorder=5)
    if q:
        ax.plot(*BALOGUN_Q, marker="o", ms=11, mfc="none", mec="k", mew=1.0, zorder=5)
        ax.text(BALOGUN_Q[0] - 1500, BALOGUN_Q[1] + 2500, "Q (Balogun 2019)", fontsize=6, ha="right",
                path_effects=halo, zorder=5)
    if scalebar:
        x0, y0 = ext[0] + 3000, ext[2] + 3000
        for i, c in enumerate(["k", "w", "k", "w"]):
            ax.add_patch(Rectangle((x0 + i * 2500, y0), 2500, 600, fc=c, ec="k", lw=0.5, zorder=6))
        ax.text(x0, y0 + 900, "0", fontsize=6, ha="center", path_effects=halo, zorder=6)
        ax.text(x0 + 10000, y0 + 900, "10 km", fontsize=6, ha="center", path_effects=halo, zorder=6)
        xn, yn = ext[1] - 4000, ext[2] + 3500
        ax.annotate("N", xy=(xn, yn + 5500), xytext=(xn, yn), ha="center", fontsize=8, weight="bold",
                    arrowprops=dict(arrowstyle="-|>", color="k", lw=1.2), path_effects=halo, zorder=6)
    ax.set_title(title, fontsize=9, weight="bold")

def shade(g, vert_exag=2.0, az=315, alt=45):
    ls = LightSource(azdeg=az, altdeg=alt)
    v = np.nan_to_num(g.values, nan=np.nanmedian(g.values))
    return ls.hillshade(v[::-1], vert_exag=vert_exag, dx=30, dy=30)[::-1]

def pct(v, lo=2, hi=98):
    return np.nanpercentile(v, [lo, hi])

def show(ax, g, cmap, vmin=None, vmax=None, shade_with=None, alpha_shade=0.35):
    ext = utm_extent(g)
    if vmin is None: vmin, vmax = pct(g.values)
    im = ax.imshow(np.ma.masked_invalid(g.values), origin="lower", extent=ext, cmap=cmap, vmin=vmin,
                   vmax=vmax, interpolation="nearest")
    if shade_with is not None:
        hs = np.ma.masked_array(shade_with, mask=np.isnan(g.values))
        ax.imshow(hs, origin="lower", extent=ext, cmap="gray", alpha=alpha_shade, interpolation="nearest")
    return im

def cbar(fig, ax, im, label):
    cb = fig.colorbar(im, ax=ax, shrink=0.55, pad=0.02, aspect=30)
    cb.set_label(label, fontsize=7); cb.ax.tick_params(labelsize=6)

def credit(fig, extra="", width=150):
    import textwrap
    txt = "\n".join(textwrap.fill(part, width) for part in (CREDIT + extra).split("\n"))
    fig.text(0.01, 0.005, txt, fontsize=5.5, color="#444", ha="left", va="bottom")

tmi_hs = shade(tmi, vert_exag=0.05)

# %% 6. Figure 1 — stitched TMI
fig, ax = plt.subplots(figsize=(6.2, 10.5), dpi=220)
im = show(ax, tmi, "turbo", shade_with=tmi_hs, alpha_shade=0.3)
cbar(fig, ax, im, "Residual TMI (nT, MinDiver gradient-enhanced grid)")
furniture(ax, tmi, "Total magnetic intensity — sheets 223 + 202 stitched")
nd_x, nd_y = to_utm.transform(4.62, 8.88)
ax.text(nd_x, nd_y, "no data in\nsheet-202 file", fontsize=7, ha="center", color="#555", style="italic")
gx, gy = to_utm.transform(4.575, 8.555)
ax.annotate("data gap\n(masked in file)", xy=(gx, gy), xytext=(gx + 9000, gy + 6000), fontsize=6, color="#333",
            arrowprops=dict(arrowstyle="-", lw=0.6, color="#333"),
            path_effects=[pe.withStroke(linewidth=2, foreground="white")])
credit(fig); fig.tight_layout(rect=(0, 0.01, 1, 1)); fig.savefig(FIG / "fig01_tmi_stitched.png", bbox_inches="tight", pad_inches=0.15); plt.close(fig)

# %% 7. Figure 2 — enhancement panel
panels = [("dz", "First vertical derivative", "nT/m", "RdBu_r", "sym"),
          ("asig", "Analytic signal (total gradient)", "nT/m", "magma", "log"),
          ("tilt", "Tilt derivative", "degrees", "RdYlBu_r", (-90, 90)),
          ("uc1", "Upward continued 1 km", "nT", "turbo", None)]
fig, axs = plt.subplots(1, 4, figsize=(16, 8.4), dpi=200)
for ax, (k, t, u, cm, mode) in zip(axs, panels):
    g = prod[k]
    if mode == "sym":
        lim = np.nanpercentile(np.abs(g.values), 98); im = show(ax, g, cm, -lim, lim)
    elif mode == "log":
        lo, hi = pct(g.values, 2, 99.5)
        im = ax.imshow(np.ma.masked_invalid(g.values), origin="lower", extent=utm_extent(g), cmap=cm,
                       norm=matplotlib.colors.LogNorm(max(lo, 1e-4), hi), interpolation="nearest")
    elif isinstance(mode, tuple):
        im = show(ax, g, cm, *mode)
    else:
        im = show(ax, g, cm, shade_with=shade(g, 0.3), alpha_shade=0.25)
    cbar(fig, ax, im, u)
    furniture(ax, g, t, label_ll=(k == "dz"), scalebar=(k == "dz"))
credit(fig, "  Derivatives after 150 m Gaussian low-pass. No reduction-to-pole: inclination ≈ -8°.", width=260)
fig.tight_layout(rect=(0, 0.015, 1, 1)); fig.savefig(FIG / "fig02_enhancements.png", bbox_inches="tight", pad_inches=0.15); plt.close(fig)

# %% 8. Figure 3 — hero: tilt derivative over DEM hillshade
fig, ax = plt.subplots(figsize=(6.2, 10.5), dpi=220)
if dem is not None:
    ax.imshow(shade(dem, vert_exag=3), origin="lower", extent=utm_extent(dem), cmap="gray", interpolation="nearest")
im = ax.imshow(np.ma.masked_invalid(prod["tilt400"].values), origin="lower", extent=utm_extent(tmi),
               cmap="RdYlBu_r", vmin=-90, vmax=90, alpha=0.8, interpolation="nearest")
cbar(fig, ax, im, "Tilt derivative (degrees)")
furniture(ax, tmi, "What's under Ilorin? Tilt derivative of the new survey")
credit(fig, "\nTilt derivative after a 400 m Gaussian low-pass. Grey-shaded relief where there is no magnetic data: Copernicus DEM GLO-30 (© DLR/Airbus, ESA/EU). At low latitude the tilt zero-contour tracks source edges only approximately.", width=150)
fig.tight_layout(rect=(0, 0.02, 1, 1)); fig.savefig(FIG / "fig03_tilt_hero.png", bbox_inches="tight", pad_inches=0.15); plt.close(fig)

# %% 9. Figure 4 — K / eTh / eU ternary + DEM
K, TH, U = grids["POTASSIUM"], grids["eTHORIUM"], grids["eURANIUM"]
def stretch(g, lo=2, hi=98):
    a, b = pct(g.values, lo, hi); return np.clip((g.values - a) / (b - a), 0, 1)
rgb = np.dstack([stretch(K), stretch(TH), stretch(U)])
alpha = np.isfinite(K.values) & np.isfinite(TH.values) & np.isfinite(U.values)
rgba = np.dstack([np.nan_to_num(rgb), alpha.astype(float)])
ncols = 2 if dem is not None else 1
fig, axs = plt.subplots(1, ncols, figsize=(6.0 * ncols + 0.8, 10.2), dpi=200)
axs = np.atleast_1d(axs)
axs[0].imshow(rgba, origin="lower", extent=utm_extent(K), interpolation="nearest")
furniture(axs[0], K, "Radiometric ternary: K (red) – eTh (green) – eU (blue)")
tri = axs[0].inset_axes([0.07, 0.80, 0.34, 0.12]); tri.axis("off")  # legend sits in the no-data block
n = 60; tx, ty, tc = [], [], []
for i in range(n + 1):
    for j in range(n + 1 - i):
        r, g_, b = i / n, j / n, 1 - i / n - j / n
        b = max(b, 0.0); tx.append(g_ + 0.5 * b); ty.append(b * 0.866); tc.append((r, g_, b))
tri.scatter(tx, ty, c=tc, s=2, marker="s")
for (x, y, s, ha) in [(0, -0.12, "K", "center"), (1, -0.12, "eTh", "center"), (0.5, 0.92, "eU", "center")]:
    tri.text(x, y, s, fontsize=6, ha=ha, weight="bold")
tri.set_xlim(-0.1, 1.1); tri.set_ylim(-0.2, 1.0)
if dem is not None:
    d = axs[1]
    im = show(d, dem, "terrain", *pct(dem.values, 1, 99.5), shade_with=shade(dem, 3), alpha_shade=0.45)
    cbar(fig, d, im, "Elevation (m, Copernicus GLO-30)")
    furniture(d, dem, "Terrain (Copernicus DEM GLO-30)", q=False, scalebar=False, label_ll=False)
credit(fig, "  Ternary: linear 2–98 % stretch per channel; K in %, eTh and eU in ppm. DEM © DLR/Airbus, ESA/EU.")
fig.tight_layout(rect=(0, 0.015, 1, 1)); fig.savefig(FIG / "fig04_ternary_dem.png", bbox_inches="tight", pad_inches=0.15); plt.close(fig)

# %% 10. Figure 5 — seam check around 8.5°N (which sheet supplied each cell + profiles)
yc = to_utm.transform(4.55, 8.5)[1]
win = dict(northing=slice(yc - 6000, yc + 6000))
fig = plt.figure(figsize=(12, 8), dpi=200)
gs = fig.add_gridspec(2, 3, height_ratios=[1, 0.8])
a0, a1, a2 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2])
s = source_map.sel(**win)
a0.imshow(s.values, origin="lower", extent=utm_extent(s), cmap=matplotlib.colors.ListedColormap(["#ddd", "#4c72b0", "#dd8452"]),
          vmin=-0.5, vmax=2.5, interpolation="nearest")
a0.set_title("Which sheet supplied each 30 m cell\n(blue = 223, orange = 202)", fontsize=8)
t = tmi.sel(**win); a1.imshow(t.values, origin="lower", extent=utm_extent(t), cmap="turbo", vmin=pct(t.values)[0], vmax=pct(t.values)[1])
a1.set_title("TMI across the 8.50°N join", fontsize=8)
z = prod["dz"].sel(**win); lim = np.nanpercentile(np.abs(z.values), 98)
a2.imshow(z.values, origin="lower", extent=utm_extent(z), cmap="RdBu_r", vmin=-lim, vmax=lim)
a2.set_title("1VD across the join (seams show up first here)", fontsize=8)
lon = np.linspace(4.45, 5.05, 50); sx, sy = to_utm.transform(lon, np.full_like(lon, 8.5))
for a in (a0, a1, a2):
    a.plot(sx, sy, "k--", lw=0.8); a.set_xlim(*utm_extent(s)[:2]); a.set_ylim(*utm_extent(s)[2:]); a.set_aspect("auto")
    a.tick_params(labelsize=6)
    a.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v/KM:.0f}"))
    a.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v/KM:.0f}"))
    a.plot(*ILORIN, marker="*", ms=9, mfc="gold", mec="k")
ap = fig.add_subplot(gs[1, :])
for xe in [675000, 690000, 705000]:
    col = tmi.sel(easting=xe, method="nearest").sel(**win)
    ap.plot((col.northing - yc) / KM, col.values, lw=1, label=f"E {xe/KM:.0f} km")
ap.axvline(0, color="k", ls="--", lw=0.8)
ap.set_xlabel("km north of the 8.50°N sheet boundary (at Ilorin)", fontsize=8); ap.set_ylabel("TMI (nT)", fontsize=8)
ap.legend(fontsize=7); ap.tick_params(labelsize=7)
# quantitative check: TMI change between vertically adjacent cells that straddle the join
src = source_map.values
dyy = np.abs(np.diff(tmi.values, axis=0))
cross = (src[:-1] == 1) & (src[1:] == 2) & np.isfinite(dyy)
r, c = np.where(cross)
near = np.concatenate([dyy[np.clip(r + k, 0, dyy.shape[0] - 1), c] for k in (-30, -20, -10, 10, 20, 30)])
near = near[np.isfinite(near)]
seam_txt = (f"{cross.sum()} cell pairs straddle the join. Median |ΔTMI| across it {np.median(dyy[cross]):.2f} nT "
            f"(p95 {np.percentile(dyy[cross], 95):.1f}) vs {np.median(near):.2f} nT (p95 {np.percentile(near, 95):.1f}) "
            "for the same columns 0.3–0.9 km away. No overlapping cells: the two sheet files tile exactly.")
print("SEAM:", seam_txt)
ap.text(0.01, 0.03, seam_txt, transform=ap.transAxes, fontsize=7, va="bottom",
        bbox=dict(fc="white", ec="#999", lw=0.5))
ap.set_title("N–S TMI profiles across the join: no level step, no doubled values", fontsize=8)
fig.suptitle("Seam check, sheets 223/202", fontsize=10, weight="bold")
credit(fig); fig.tight_layout(rect=(0, 0.015, 1, 0.97)); fig.savefig(FIG / "fig05_seam_check.png", bbox_inches="tight", pad_inches=0.15); plt.close(fig)

# %% 11. Figure 6 — upward continuation and residual
fig, axs = plt.subplots(1, 3, figsize=(13, 8.4), dpi=200)
for ax, (g, t, cm, sym) in zip(axs, [(prod["uc1"], "Upward continued 1 km", "turbo", False),
                                     (prod["uc3"], "Upward continued 3 km (regional)", "turbo", False),
                                     (prod["resid3"], "TMI minus 3 km regional (residual)", "RdBu_r", True)]):
    if sym:
        lim = np.nanpercentile(np.abs(g.values), 98); im = show(ax, g, cm, -lim, lim)
    else:
        im = show(ax, g, cm)
    cbar(fig, ax, im, "nT"); furniture(ax, g, t, label_ll=(ax is axs[0]), scalebar=(ax is axs[0]))
credit(fig); fig.tight_layout(rect=(0, 0.015, 1, 1)); fig.savefig(FIG / "fig06_upward_continuation.png", bbox_inches="tight", pad_inches=0.15); plt.close(fig)

# %% 12. Figure 7 — RTP experiment (negative result)
if rtp is not None:
    fig, axs = plt.subplots(1, 2, figsize=(9.5, 8.6), dpi=180)
    im = show(axs[0], tmi, "turbo"); cbar(fig, axs[0], im, "nT"); furniture(axs[0], tmi, "TMI (input)")
    lo, hi = pct(rtp.values, 2, 98)
    im = show(axs[1], rtp, "turbo", lo, hi); cbar(fig, axs[1], im, "nT (not physical)")
    furniture(axs[1], rtp, f"RTP at I={INC}°, D={DEC}° — UNSTABLE, not used", label_ll=False, scalebar=False)
    credit(fig, "  Low-latitude RTP amplifies N–S wavenumbers along the declination: note N–S streaking & inflated amplitudes.")
    fig.tight_layout(rect=(0, 0.015, 1, 1)); fig.savefig(FIG / "fig07_rtp_failed_experiment.png", bbox_inches="tight", pad_inches=0.15); plt.close(fig)
    print("RTP amplitude ratio (p98-p2 RTP / TMI):", (hi - lo) / np.subtract(*pct(tmi.values)[::-1]))

for f in sorted(FIG.glob("*.png")):
    print("wrote", f)
