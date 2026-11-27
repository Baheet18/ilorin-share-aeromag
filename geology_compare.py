# %% [markdown]
# # Radiometric ternary vs the published NGSA geology (Kwara State map)
# Compares the stitched MinDiver K / eTh / eU grids with the NGSA "Geological and Mineral Resources Map of
# Kwara State" (rasterised to the 35 m grid by geology_extract.py). Writes fig11–fig13.
# A consistency check at map scale, not a new geological map. Nothing is interpolated into the
# no-data block; the thesis window is shown where it falls.

# %% Reuse imports, paths and plotting helpers from ilorin_tour.py (no existing figure is rewritten)
from pathlib import Path
HERE = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
_src = (HERE / "ilorin_tour.py").read_text().split("# %% ")
_cell = {c.split("\n", 1)[0].strip(): c.split("\n", 1)[1] for c in _src if "\n" in c}
exec(_cell["Imports and paths"])
exec(_cell["5. Map furniture"].replace("tmi_hs = shade(tmi, vert_exag=0.05)", ""))
import json
from matplotlib.patches import Patch
from matplotlib.colors import ListedColormap
from matplotlib.path import Path as MPath

K, TH, U = (xr.open_dataarray(DAT / f"ilorin_share_{c}_merged.nc").load() for c in ("POTASSIUM", "eTHORIUM", "eURANIUM"))
G = xr.open_dataarray(DAT / "geology" / "kwara_geology_on_rad35m.nc").load()
META = json.loads((DAT / "geology" / "georef_meta.json").read_text())
_ex = (HERE / "geology_extract.py").read_text()
LEGEND = eval(_ex[_ex.index("LEGEND = [") + 9:_ex.index("]\ncol2leg") + 1])
g = G.values.astype(int)
valid = np.isfinite(K.values) & np.isfinite(TH.values) & np.isfinite(U.values)
GEO_CREDIT = ("\nGeology: NGSA, Geological and Mineral Resources Map of Kwara State, Nigeria (2022 print; ngsa.gov.ng), "
              f"georeferenced to its 20′ graticule ticks (RMS {META['rms_pt']*META['m_per_pt']:.0f} m), "
              f"map raster ≈{META['map_pixel_m']:.0f} m pixels, print scale ≈1:600 000. White = outside Kwara State on that map.")

# %% Thesis window (same construction as thesis_window.py)
LON0, LON1, LAT0, LAT1 = 4.5, 4 + 35 / 60, 8 + 55 / 60, 9.0
t = np.linspace(0, 1, 60)
ring_ll = np.vstack([np.c_[LON0 + (LON1 - LON0) * t, np.full_like(t, LAT0)], np.c_[np.full_like(t, LON1), LAT0 + (LAT1 - LAT0) * t],
                     np.c_[LON1 - (LON1 - LON0) * t, np.full_like(t, LAT1)], np.c_[np.full_like(t, LON0), LAT1 - (LAT1 - LAT0) * t]])
bx, by = to_utm.transform(ring_ll[:, 0], ring_ll[:, 1])
halo = [pe.withStroke(linewidth=2.4, foreground="white")]
def draw_box(ax, label=True, fs=6.5):
    ax.plot(bx, by, color="#c2185b", lw=1.6, zorder=7)
    ax.fill(bx, by, facecolor="none", edgecolor="#c2185b", hatch="////", lw=0, zorder=7, alpha=0.6)
    if label == "below":
        ax.text(min(bx) + 400, min(by) - 900, "BSc 2024\nwindow", fontsize=fs, color="#880e4f", weight="bold",
                ha="left", va="top", path_effects=halo, zorder=8)
    elif label:
        ax.annotate("BSc 2024 window", xy=(max(bx), np.mean(by)), xytext=(max(bx) + 3000, np.mean(by) - 6000),
                    fontsize=fs, color="#880e4f", weight="bold", ha="left", va="top",
                    arrowprops=dict(arrowstyle="-", color="#880e4f", lw=0.8), path_effects=halo, zorder=8)
E2, N2 = np.meshgrid(K.easting.values, K.northing.values)
in_box = MPath(np.c_[bx, by]).contains_points(np.c_[E2.ravel(), N2.ravel()]).reshape(E2.shape)

# %% Mapped contacts and distance to the nearest contact
edge = np.zeros_like(g, bool)
for a in (0, 1):
    d = np.diff(g, axis=a) != 0
    both = (np.take(g, range(1, g.shape[a]), axis=a) > 0) & (np.take(g, range(0, g.shape[a] - 1), axis=a) > 0)
    if a == 0: edge[1:] |= d & both
    else: edge[:, 1:] |= d & both
dist_c = ndi.distance_transform_edt(~edge) * 35.0
BUF = 1000.0   # m: georeference RMS ~0.07 km + drafting/compilation accuracy of a ~1:600k map (~0.5–1 km)
gap_outline = ndi.binary_dilation(~valid) & valid      # edge of radiometric no-data (for the geology panel)

def stretch(v, lo=2, hi=98):
    a, b = np.nanpercentile(v, [lo, hi]); return np.clip((v - a) / (b - a), 0, 1)
rgb = np.dstack([stretch(K.values), stretch(TH.values), stretch(U.values)])
rgba = np.dstack([np.nan_to_num(rgb), valid.astype(float)])
ext = utm_extent(K)
present = [i for i in range(1, len(LEGEND) + 1) if (g == i).sum() > 500]
cols = np.ones((len(LEGEND) + 1, 4)); cols[0] = (1, 1, 1, 1)
for i, (c, *_r) in enumerate(LEGEND): cols[i + 1, :3] = np.array(c) / 255
geo_rgba = cols[g]

def ternary_key(ax):
    tri = ax.inset_axes([0.25, 0.80, 0.24, 0.11]); tri.axis("off")
    n = 50; tx, ty, tc = [], [], []
    for i in range(n + 1):
        for j in range(n + 1 - i):
            r, g_, b = i / n, j / n, max(1 - i / n - j / n, 0.0); tx.append(g_ + 0.5 * b); ty.append(b * 0.866); tc.append((r, g_, b))
    tri.scatter(tx, ty, c=tc, s=2, marker="s")
    for (x, y, s) in [(0, -0.12, "K"), (1, -0.12, "eTh"), (0.5, 0.92, "eU")]:
        tri.text(x, y, s, fontsize=6, ha="center", weight="bold")
    tri.set_xlim(-0.1, 1.1); tri.set_ylim(-0.2, 1.0)

# %% Figure 11 — ternary with NGSA contacts | NGSA geology with the radiometric gap outlined
fig, axs = plt.subplots(1, 2, figsize=(13.2, 11.6), dpi=200)
axs[0].imshow(rgba, origin="lower", extent=ext, interpolation="nearest")
axs[0].imshow(np.ma.masked_where(~(edge & valid), edge), origin="lower", extent=ext, cmap=ListedColormap(["white"]),
              interpolation="nearest", alpha=0.9)
furniture(axs[0], K, "New-survey ternary (K–eTh–eU) with NGSA mapped contacts (white)")
ternary_key(axs[0]); draw_box(axs[0], label="below")
axs[1].imshow(geo_rgba, origin="lower", extent=ext, interpolation="nearest")
axs[1].imshow(np.ma.masked_where(~edge, edge), origin="lower", extent=ext, cmap=ListedColormap(["#333"]), interpolation="nearest", alpha=0.6)
axs[1].imshow(np.ma.masked_where(valid, np.ones_like(g)), origin="lower", extent=ext, cmap=ListedColormap(["#888"]),
              alpha=0.35, interpolation="nearest")
furniture(axs[1], K, "Published geology: NGSA Kwara State map (≈1:600 000 print)", scalebar=False, label_ll=False)
draw_box(axs[1])
nx_, ny_ = to_utm.transform(4.66, 8.80)
axs[1].text(nx_, ny_, "grey veil = no new-survey\nradiometric data here", fontsize=6.5, ha="center", color="#222", style="italic", path_effects=halo)
_tx, _ty = to_utm.transform(4.515, 8.775)
axs[0].text(_tx, _ty, "no data in sheet-202 file", fontsize=6.5, ha="left", color="#555", style="italic")
handles = [Patch(fc=cols[i, :3], ec="#444", lw=0.4, label=f"{LEGEND[i-1][1]} – {LEGEND[i-1][2]}") for i in present]
handles.append(Patch(fc="white", ec="#444", lw=0.4, label="not mapped (outside Kwara State on source map)"))
fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=6.3, frameon=False, bbox_to_anchor=(0.5, 0.045))
credit(fig, "  Ternary: linear 2–98 % stretch per channel (K %, eTh/eU ppm assumed)." + GEO_CREDIT +
       " Contacts are map-scale lines: treat ±1 km as uncertain.", width=230)
fig.tight_layout(rect=(0, 0.135, 1, 1)); fig.savefig(FIG / "fig11_ternary_vs_ngsa_geology.png", bbox_inches="tight", pad_inches=0.15); plt.close(fig)

# %% Figure 12 — radiometric values per mapped unit (cells > 1 km from any mapped contact)
interior = valid & (g > 0) & (dist_c > BUF)
order = [i for i in present if (interior & (g == i)).sum() >= 2000]
GROUP_ORDER = ["Sediments", "Older Granitoids", "Meta-sediments / meta-volcanics", "Gneiss-Migmatite Complex", "Quartz veins"]
order.sort(key=lambda i: (GROUP_ORDER.index(LEGEND[i - 1][3]), LEGEND[i - 1][1]))
stats = {}
fig, axs = plt.subplots(1, 3, figsize=(13, 5.2), dpi=200)
for ax, (v, lab) in zip(axs, [(K.values, "K (%)"), (TH.values, "eTh (ppm)"), (U.values, "eU (ppm)")]):
    data = [v[interior & (g == i)] for i in order]
    bp = ax.boxplot(data, vert=True, whis=(5, 95), showfliers=False, patch_artist=True, widths=0.65)
    for patch, i in zip(bp["boxes"], order):
        patch.set_facecolor(cols[i, :3]); patch.set_edgecolor("#333")
    for m in bp["medians"]: m.set_color("k")
    ax.set_xticks(range(1, len(order) + 1)); ax.set_xticklabels([LEGEND[i - 1][1] for i in order], fontsize=7)
    ax.set_ylabel(lab, fontsize=8); ax.tick_params(labelsize=7); ax.grid(axis="y", lw=0.3, alpha=0.5)
    ax.set_title(lab.split()[0] + " by NGSA mapped unit", fontsize=9, weight="bold")
for i in order:
    m = interior & (g == i)
    stats[LEGEND[i - 1][1]] = dict(name=LEGEND[i - 1][2], group=LEGEND[i - 1][3], n_interior=int(m.sum()),
                                   n_all=int((valid & (g == i)).sum()),
                                   K=float(np.median(K.values[m])), eTh=float(np.median(TH.values[m])), eU=float(np.median(U.values[m])))
credit(fig, "\nBoxes: 25–75 %, whiskers 5–95 %, cells of the 35 m grid more than 1 km from a mapped contact (to limit georeference / "
            "map-scale mixing). Units with <2000 such cells omitted." + GEO_CREDIT, width=210)
fig.tight_layout(rect=(0, 0.09, 1, 1)); fig.savefig(FIG / "fig12_radiometrics_by_mapped_unit.png", bbox_inches="tight", pad_inches=0.15); plt.close(fig)

# %% Figure 13 — map-scale consistency: does the radiometric signature match the mapped rock GROUP?
# Inputs: log K, log eTh, log eU smoothed to ~map scale (Gaussian sigma 250 m, NaN-aware).
# Groups trained on interior cells, nearest group by pooled-covariance (LDA-style) distance, equal priors.
# Quartz-vein polygons (qS) and units with tiny areas are not tested.
def nan_smooth(v, sigma_cells):
    m = np.isfinite(v); a = ndi.gaussian_filter(np.where(m, v, 0.0), sigma_cells); w = ndi.gaussian_filter(m.astype(float), sigma_cells)
    out = a / np.where(w > 0.3, w, np.nan); out[~m] = np.nan; return out
feat = np.dstack([nan_smooth(np.log(np.clip(x.values, 0.01, None)), 250 / 35) for x in (K, TH, U)])
GROUPS = ["Sediments", "Older Granitoids", "Meta-sediments / meta-volcanics", "Gneiss-Migmatite Complex"]
grp = np.full(g.shape, -1)
for i, (_, code, name, gname) in enumerate(LEGEND):
    if gname in GROUPS: grp[g == i + 1] = GROUPS.index(gname)
ok = np.all(np.isfinite(feat), 2) & valid
train = ok & (grp >= 0) & (dist_c > BUF)
mus = np.array([feat[train & (grp == k)].mean(0) for k in range(len(GROUPS))])
cov = sum(np.cov(feat[train & (grp == k)].T) * (train & (grp == k)).sum() for k in range(len(GROUPS))) / train.sum()
ci = np.linalg.inv(cov)
X = feat[ok]
d2 = np.stack([np.einsum("ij,jk,ik->i", X - mu, ci, X - mu) for mu in mus], 1)
pred = np.full(g.shape, -1); pred[ok] = d2.argmin(1)
tested = ok & (grp >= 0)
cls = np.zeros(g.shape, int)                       # 0 no radiometric data
cls[valid & ~tested] = 1                           # not tested (unmapped on Kwara map / quartz veins / no features)
cls[tested & (dist_c <= BUF)] = 2                  # within 1 km of a mapped contact: uncertain
T_AMB = 4.0   # squared-distance margin (likelihood ratio e^2 ≈ 7) below which own group is "nearly as good"
d2own = np.full(g.shape, np.nan); d2min = np.full(g.shape, np.nan)
_gi = np.clip(grp[ok], 0, None)
d2own[ok] = d2[np.arange(d2.shape[0]), _gi]; d2min[ok] = d2.min(1)
delta = d2own - d2min
inner = tested & (dist_c > BUF)
cls[inner & (delta == 0)] = 3                       # fits mapped group best
cls[inner & (delta > 0) & (delta <= T_AMB)] = 4     # ambiguous: radiometrics cannot separate the groups here
cls[inner & (delta > T_AMB)] = 5                    # clearly closer to another group
conf = np.zeros((len(GROUPS), len(GROUPS)), int)
for a in range(len(GROUPS)):
    for b in range(len(GROUPS)):
        conf[a, b] = int((tested & (dist_c > BUF) & (grp == a) & (pred == b)).sum())
agree_rate = {GROUPS[a]: float(conf[a, a] / conf[a].sum()) for a in range(len(GROUPS))}
overall = float(np.trace(conf) / conf.sum())
# chance baseline: shuffle-free reference = agreement expected if predictions ignored the map (marginal products)
chance = float(sum(conf[a].sum() * conf[:, a].sum() for a in range(len(GROUPS))) / conf.sum() ** 2)
ccol = ["#d9d9d9", "#f4f4f4", "#ffd54f", "#2e7d32", "#9fa8da", "#c62828"]
fig, ax = plt.subplots(figsize=(6.6, 11.0), dpi=220)
ax.imshow(cls, origin="lower", extent=ext, cmap=ListedColormap(ccol), vmin=-0.5, vmax=5.5, interpolation="nearest")
ax.imshow(np.ma.masked_where(~(edge & valid), edge), origin="lower", extent=ext, cmap=ListedColormap(["#222"]), interpolation="nearest", alpha=0.5)
furniture(ax, K, "Radiometrics vs NGSA geology: map-scale consistency (rock groups)")
draw_box(ax)
ax.text(nx_, ny_, "no data in\nsheet-202 file", fontsize=7, ha="center", color="#555", style="italic")
labels = ["no new-survey radiometric data", "not tested (unmapped on Kwara map, quartz veins)",
          "within 1 km of a mapped contact (uncertain)",
          f"signature fits mapped group best ({100*(cls == 3).sum()/inner.sum():.0f} % of tested interior)",
          f"ambiguous: groups overlap radiometrically ({100*(cls == 4).sum()/inner.sum():.0f} %)",
          f"clearly closer to another group ({100*(cls == 5).sum()/inner.sum():.0f} %) — not a discovery, see caveats"]
ax.legend(handles=[Patch(fc=c, ec="#555", lw=0.4, label=l) for c, l in zip(ccol, labels)], loc="lower center",
          bbox_to_anchor=(0.5, -0.23), fontsize=6.5, frameon=False, ncol=1)
credit(fig, "\nNearest-group classification of smoothed (σ 250 m) log K, eTh, eU, trained on the same map's interior cells; "
            f"best-fit agreement {100*overall:.0f} % vs {100*chance:.0f} % expected by chance; 'ambiguous' = own group within a likelihood ratio of ~7 of the best. Colours show consistency with a ~1:600 000 compiled "
            "map, not new geology: misfits can be map scale, regolith/laterite and alluvium, vegetation/moisture, or georeference error." + GEO_CREDIT, width=150)
fig.tight_layout(rect=(0, 0.06, 1, 1)); fig.savefig(FIG / "fig13_radiometric_geology_consistency.png", bbox_inches="tight", pad_inches=0.15); plt.close(fig)

# %% Numbers for NOTES.md
summary = dict(
    mapped_and_valid_frac=float((valid & (g > 0)).sum() / valid.sum()),
    thesis_window_units={(LEGEND[k - 1][1] if k else "unmapped"): float(v) for k, v in zip(*np.unique(g[in_box], return_counts=True))},
    unit_medians_interior=stats, groups=GROUPS, confusion_rows_mapped_cols_pred=conf.tolist(),
    agreement_by_group=agree_rate, overall_agreement=overall, chance_agreement=chance,
    share_of_tested_within_1km=float((cls == 2).sum() / tested.sum()),
    interior_fit_ambiguous_misfit=[float((cls == k).sum() / inner.sum()) for k in (3, 4, 5)],
    clear_misfit_by_group={GROUPS[k]: float(((cls == 5) & (grp == k)).sum() / (inner & (grp == k)).sum()) for k in range(len(GROUPS))},
    ambiguous_by_group={GROUPS[k]: float(((cls == 4) & (grp == k)).sum() / (inner & (grp == k)).sum()) for k in range(len(GROUPS))})
(DAT / "geology" / "comparison_summary.json").write_text(json.dumps(summary, indent=1))
print(json.dumps(summary, indent=1))
for f in ["fig11_ternary_vs_ngsa_geology.png", "fig12_radiometrics_by_mapped_unit.png", "fig13_radiometric_geology_consistency.png"]:
    print("wrote", FIG / f)
