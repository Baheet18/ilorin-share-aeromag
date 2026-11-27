# %% [markdown]
# # Overlay: Baheet's 2024 BSc thesis window on the stitched MinDiver maps
# Window (from the July 2024 Unilorin BSc maps, "part of Share area, sheet 202"):
# 4°30'–4°35'E, 8°55'–9°00'N. Those maps were labelled WGS84 / UTM 32N (old NGSA/Fugro grids);
# here the box is rebuilt from its GEOGRAPHIC bounds in the project CRS (WGS84 / UTM 31N).
# No values are interpolated into the no-data block. Reuses helpers from ilorin_tour.py.

# %% Reuse imports, paths and plotting helpers from ilorin_tour.py (no figures re-written)
from pathlib import Path
HERE = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
_src = (HERE / "ilorin_tour.py").read_text().split("# %% ")
_cell = {c.split("\n", 1)[0].strip(): c.split("\n", 1)[1] for c in _src if "\n" in c}
exec(_cell["Imports and paths"])
import xarray as xr
tmi = xr.open_dataarray(DAT / "ilorin_share_TMI_merged.nc").load()
exec(_cell["2. Prepare TMI for FFT filters: fill gaps smoothly + pad (then re-mask afterwards)"])
exec(_cell["5. Map furniture"])

# %% Thesis window in geographic and UTM 31N coordinates
LON0, LON1 = 4.5, 4 + 35 / 60          # 4°30'E – 4°35'E
LAT0, LAT1 = 8 + 55 / 60, 9.0          # 8°55'N – 9°00'N
corners_ll = [(LON0, LAT0), (LON1, LAT0), (LON1, LAT1), (LON0, LAT1)]
corners_31 = [to_utm.transform(lo, la) for lo, la in corners_ll]
to_32 = pyproj.Transformer.from_crs("EPSG:4326", "EPSG:32632", always_xy=True)
corners_32 = [to_32.transform(lo, la) for lo, la in corners_ll]
# densified outline (edges of a lat/lon box are not perfectly straight in UTM)
t = np.linspace(0, 1, 60)
ring_ll = np.vstack([np.c_[LON0 + (LON1 - LON0) * t, np.full_like(t, LAT0)],
                     np.c_[np.full_like(t, LON1), LAT0 + (LAT1 - LAT0) * t],
                     np.c_[LON1 - (LON1 - LON0) * t, np.full_like(t, LAT1)],
                     np.c_[np.full_like(t, LON0), LAT1 - (LAT1 - LAT0) * t]])
bx, by = to_utm.transform(ring_ll[:, 0], ring_ll[:, 1])
print("Thesis window corners (lon, lat) -> UTM 31N (E, N) | UTM 32N (E, N)")
for ll, u31, u32 in zip(corners_ll, corners_31, corners_32):
    print(f"  {ll[0]:.4f}E {ll[1]:.4f}N -> 31N {u31[0]:.1f} {u31[1]:.1f} | 32N {u32[0]:.1f} {u32[1]:.1f}")

# %% Check: is the whole window inside the no-data mask (every channel)?
from matplotlib.path import Path as MPath
poly = MPath(np.c_[bx, by])
def inside_stats(g):
    E, N = np.meshgrid(g.easting.values, g.northing.values)
    ins = poly.contains_points(np.c_[E.ravel(), N.ravel()]).reshape(E.shape)
    return int(ins.sum()), int(np.isfinite(g.values[ins]).sum())
report = {}
for ch in CHANNELS:
    g = tmi if ch == "TMI" else xr.open_dataarray(DAT / f"ilorin_share_{ch}_merged.nc")
    report[ch] = inside_stats(g)
    print(f"  {ch}: {report[ch][0]} cell centres inside window, {report[ch][1]} with data")
# distance from window to nearest valid TMI cell
valid = np.isfinite(tmi.values)
E, N = np.meshgrid(tmi.easting.values, tmi.northing.values)
ins_tmi = poly.contains_points(np.c_[E.ravel(), N.ravel()]).reshape(E.shape)
dist = ndi.distance_transform_edt(~valid) * 30.0          # metres to nearest cell WITH data
dmin = dist[ins_tmi].min()
print(f"  nearest valid TMI cell to any cell inside the window: {dmin/1000:.2f} km")
ext_ = utm_extent(tmi)
print(f"  window W edge E={min(bx):.0f} vs grid W edge {ext_[0]:.0f}; N edge max N={max(by):.0f} vs grid N edge {ext_[3]:.0f}")
inside_ok = all(v[1] == 0 for v in report.values())

# %% Figure helpers
halo = [pe.withStroke(linewidth=2.4, foreground="white")]
def draw_box(ax, label=True, fs=7):
    ax.plot(bx, by, color="#c2185b", lw=1.6, zorder=7)
    ax.fill(bx, by, facecolor="none", edgecolor="#c2185b", hatch="////", lw=0, zorder=7, alpha=0.6)
    if label:
        ax.annotate("BSc 2024 window\n(old Fugro survey, 4°30′–4°35′E,\n8°55′–9°00′N)",
                    xy=(max(bx), np.mean(by)), xytext=(max(bx) + 3500, np.mean(by) - 7500),
                    fontsize=fs, color="#880e4f", weight="bold", ha="left", va="top",
                    arrowprops=dict(arrowstyle="-", color="#880e4f", lw=0.8),
                    path_effects=halo, zorder=8)

# %% Figure 8 — stitched TMI with the thesis window (+ zoom inset of the NW gap)
fig, ax = plt.subplots(figsize=(6.2, 10.5), dpi=220)
im = show(ax, tmi, "turbo", shade_with=tmi_hs, alpha_shade=0.3)
cbar(fig, ax, im, "Residual TMI (nT, MinDiver gradient-enhanced grid)")
furniture(ax, tmi, "Total magnetic intensity — sheets 223 + 202, with BSc 2024 window")
nd_x, nd_y = to_utm.transform(4.66, 8.80)
ax.text(nd_x, nd_y, "no data in\nsheet-202 file", fontsize=7, ha="center", color="#555", style="italic")
draw_box(ax)
credit(fig, f"\nPink hatched box: Baheet's 2024 BSc map window, rebuilt from geographic bounds in UTM 31N. "
            f"It lies entirely inside the sheet-202 no-data block ({report['TMI'][0]} TMI cells, 0 with data); "
            "nothing is interpolated there.", width=150)
fig.tight_layout(rect=(0, 0.02, 1, 1))
fig.savefig(FIG / "fig08_tmi_bsc2024_window.png", bbox_inches="tight", pad_inches=0.15); plt.close(fig)

# %% Figure 10 — zoom on the NW of sheet 202: the window, the no-data block and nearest data
zx0, zy0 = to_utm.transform(4.47, 8.68); zx1, _ = to_utm.transform(4.84, 8.68)
zy1 = utm_extent(tmi)[3]
fig, ax = plt.subplots(figsize=(7.2, 6.4), dpi=220)
ax.set_facecolor("white")                       # white = outside the sheet grid
_e = utm_extent(tmi)
ax.add_patch(Rectangle((_e[0], _e[2]), _e[1] - _e[0], _e[3] - _e[2], fc="#d9d9d9", ec="none", zorder=0))
ax.text(_e[0] - 150, zy0 + 9000, "outside sheet grid", rotation=90, fontsize=5.5, color="#777", ha="right", va="bottom")
im = ax.imshow(np.ma.masked_invalid(tmi.values), origin="lower", extent=utm_extent(tmi), cmap="turbo",
               vmin=pct(tmi.values)[0], vmax=pct(tmi.values)[1], interpolation="nearest")
ax.imshow(np.ma.masked_array(tmi_hs, mask=np.isnan(tmi.values)), origin="lower", extent=utm_extent(tmi),
          cmap="gray", alpha=0.3, interpolation="nearest")
cbar(fig, ax, im, "Residual TMI (nT)")
for lat in [8.75, 8 + 55 / 60, 9.0]:
    lo = np.linspace(4.45, 4.86, 30); x, y = to_utm.transform(lo, np.full_like(lo, lat))
    ax.plot(x, y, "k:", lw=0.5)
    ax.text(zx0 + 300, to_utm.transform(4.47, lat)[1] + 250, {8.75: "8°45′N", 9.0: "9°00′N"}.get(lat, "8°55′N"),
            fontsize=6, path_effects=halo)
for lon in [4.5, 4 + 35 / 60, 4.75]:
    la = np.linspace(8.6, 9.05, 30); x, y = to_utm.transform(np.full_like(la, lon), la)
    ax.plot(x, y, "k:", lw=0.5)
    ax.text(to_utm.transform(lon, 8.69)[0], zy0 + 400, {4.5: "4°30′E", 4.75: "4°45′E"}.get(lon, "4°35′E"), fontsize=6, ha="center", path_effects=halo)
draw_box(ax, label=False)
ax.text(np.mean(bx), np.mean(by), "BSc 2024\nwindow", fontsize=8, weight="bold", color="#880e4f",
        ha="center", va="center", path_effects=halo, zorder=9)
gx, gy = to_utm.transform(4.66, 8.82)
ax.text(gx, gy, "no data in sheet-202 file\n(≈4.50–4.75°E, 8.75–9.00°N)\nnothing interpolated", fontsize=7,
        ha="center", color="#555", style="italic")
x0, y0 = zx0 + 1500, zy0 + 2500
for i, c in enumerate(["k", "w", "k", "w"]):
    ax.add_patch(Rectangle((x0 + i * 1250, y0), 1250, 300, fc=c, ec="k", lw=0.5, zorder=6))
ax.text(x0, y0 + 500, "0", fontsize=6, ha="center", path_effects=halo); ax.text(x0 + 5000, y0 + 500, "5 km", fontsize=6, ha="center", path_effects=halo)
xn, yn = zx1 - 2000, zy0 + 2000
ax.annotate("N", xy=(xn, yn + 3500), xytext=(xn, yn), ha="center", fontsize=8, weight="bold",
            arrowprops=dict(arrowstyle="-|>", color="k", lw=1.2), path_effects=halo)
ax.set_xlim(zx0, zx1); ax.set_ylim(zy0, zy1); ax.set_aspect("equal")
ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v/KM:.0f}"))
ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v/KM:.0f}"))
ax.tick_params(labelsize=7); ax.set_xlabel("Easting, km (UTM 31N)", fontsize=7); ax.set_ylabel("Northing, km", fontsize=7)
ax.set_title("Sheet 202, north-west: BSc 2024 window vs new-survey coverage", fontsize=9, weight="bold")
credit(fig, f"\nNearest new-survey data cell is {dmin/1000:.1f} km from the window. Box rebuilt from geographic bounds "
            "(4°30′–4°35′E, 8°55′–9°00′N) in UTM 31N; the original BSc maps were in UTM 32N (old Fugro grids).", width=130)
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(FIG / "fig10_nw_gap_zoom_bsc2024.png", bbox_inches="tight", pad_inches=0.15); plt.close(fig)

# %% Figure 9 — same box on the tilt derivative (400 m low-pass, as in fig03, but gap left grey)
tmi_p, tmi_mask, pads = fill_and_pad(tmi)
lp4 = hm.gaussian_lowpass(tmi_p, wavelength=400)
dz4 = hm.derivative_upward(lp4)
thd4 = np.sqrt(hm.derivative_easting(lp4) ** 2 + hm.derivative_northing(lp4) ** 2)
tilt400 = unpad(np.degrees(np.arctan2(dz4, thd4)), tmi_mask, pads)
fig, ax = plt.subplots(figsize=(6.2, 10.5), dpi=220)
im = show(ax, tilt400, "RdYlBu_r", -90, 90)
cbar(fig, ax, im, "Tilt derivative (degrees)")
furniture(ax, tmi, "Tilt derivative, with BSc 2024 window")
ax.text(nd_x, nd_y, "no data in\nsheet-202 file", fontsize=7, ha="center", color="#555", style="italic")
draw_box(ax)
credit(fig, "\nTilt derivative after a 400 m Gaussian low-pass. Pink hatched box: Baheet's 2024 BSc map window "
            "(inside the no-data block; nothing interpolated).", width=150)
fig.tight_layout(rect=(0, 0.02, 1, 1))
fig.savefig(FIG / "fig09_tilt_bsc2024_window.png", bbox_inches="tight", pad_inches=0.15); plt.close(fig)
print("inside_no_data_all_channels:", inside_ok)
print("wrote", FIG / "fig08_tmi_bsc2024_window.png", FIG / "fig09_tilt_bsc2024_window.png", FIG / "fig10_nw_gap_zoom_bsc2024.png")
