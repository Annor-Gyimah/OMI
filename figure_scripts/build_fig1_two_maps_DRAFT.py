"""DRAFT Figure 1: (a) observed drifter tracks, (b) observed and modelled tracks. Writes to figure_scripts/drafts only."""
import os
os.chdir(r"C:\Users\Annorion\Desktop\ANALYSIS\OMI")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import numpy as np, pandas as pd, xarray as xr
import cartopy.crs as ccrs, cartopy.feature as cfeature
PC = ccrs.PlateCarree()
LON0, LON1, LAT0, LAT1 = -1.0, 6.0, 3.5, 7.0
C = {1: "#0A2540", 2: "#C0392B"}
df = pd.read_csv("drifter_cleaned_noShip.csv", parse_dates=["time"])
mod = pd.read_csv("rk4_outputs/modeled_tracks_rk4.csv", parse_dates=["time"])
obs = {i: df[df.ID == i].sort_values("time") for i in (1, 2)}
m = {i: mod[mod.ID == i].sort_values("time") for i in (1, 2)}
ds = xr.open_dataset("gebco_2025_n6.68_s-4.688_w-12.773_e9.844.nc").sel(lat=slice(LAT0, LAT1), lon=slice(LON0, LON1))
ocean = np.where(ds.elevation.values < 0, -ds.elevation.values, np.nan)
levels = [0, 50, 200, 500, 1000, 1500, 2000, 3000, 4000]
cmap = LinearSegmentedColormap.from_list("b", ["#eef6fb", "#d3e8f4", "#a9d1e8", "#7bb8dc", "#529fd0", "#2f7fb8", "#1c5f96", "#0e3f6e", "#08284a"])
fig, axes = plt.subplots(2, 1, figsize=(9.5, 9.6), subplot_kw={"projection": PC}, layout="constrained")
st = lambda w: [pe.withStroke(linewidth=w, foreground="white")]
for ax, lab in zip(axes, "ab"):
    ax.set_extent([LON0, LON1, LAT0, LAT1], crs=PC)
    cf = ax.contourf(ds.lon, ds.lat, ocean, levels=levels, cmap=cmap, extend="max", transform=PC, zorder=1)
    ax.add_feature(cfeature.NaturalEarthFeature("physical", "land", "10m", edgecolor="none", facecolor="#D9C9A3"), zorder=4)
    ax.add_feature(cfeature.COASTLINE.with_scale("10m"), linewidth=.8, edgecolor="#7A6B4F", zorder=5)
    ax.add_feature(cfeature.BORDERS.with_scale("10m"), linestyle=":", linewidth=.6, edgecolor="#7A6B4F", zorder=5)
    gl = ax.gridlines(draw_labels=True, linewidth=.5, color="#9BB4C4", alpha=.5, linestyle=":")
    gl.top_labels = gl.right_labels = False
    gl.xlabel_style = gl.ylabel_style = {"size": 9}
    ax.plot([2.5, 2.5], [LAT0, LAT1], color="#37474F", ls="--", lw=1, zorder=5, transform=PC)
    ax.text(2.45, 6.82, "2.5°E", fontsize=8.5, ha="right", path_effects=st(2), zorder=7, transform=PC)
    ax.scatter([-0.02], [5.55], s=22, c="k", zorder=9, transform=PC)
    ax.text(-0.05, 5.64, "Accra", fontsize=9.5, ha="right", zorder=9, path_effects=st(2.2), transform=PC)
    ax.text(2.9, 6.72, "Gulf of Guinea", fontsize=12, style="italic", color="#1F3B52", path_effects=st(2.5), zorder=7, transform=PC) if False else None
    ax.text(5.55, 4.95, "Niger\nDelta", fontsize=9.5, color="#5A4A2A", ha="center", zorder=9, path_effects=st(2.2), transform=PC)
    for i in (1, 2):
        o = obs[i]
        ax.plot(o.lon, o.lat, color=C[i], lw=1.9, zorder=6, transform=PC)
        ax.scatter(o.lon.iloc[0], o.lat.iloc[0], marker="*", s=200, c="#F1C40F", edgecolor="k", linewidth=.7, zorder=8, transform=PC)
        ax.scatter(o.lon.iloc[-1], o.lat.iloc[-1], marker="s", s=52, c=C[i], edgecolor="white", linewidth=.8, zorder=8, transform=PC)
    ax.text(.012, .972, f"({lab})", transform=ax.transAxes, fontsize=14, fontweight="bold", va="top", zorder=20,
            bbox=dict(boxstyle="round,pad=.2", fc="white", ec="#9BB4C4"))
ax = axes[0]
ax.scatter([2.7551, .5441], [6.0075, 5.5313], s=85, facecolor="#FFEB3B", edgecolor="k", zorder=9, transform=PC)
for i, dy in ((1, .05), (2, -.12)):
    for day in pd.date_range(obs[i].time.min().normalize(), obs[i].time.max().normalize()):
        if day.day % 5 == 0:
            k = (obs[i].time - day).abs().idxmin(); r = obs[i].loc[k]
            ax.scatter(r.lon, r.lat, s=18, c=C[i], edgecolor="white", linewidth=.5, zorder=9, transform=PC)
            ax.text(r.lon, r.lat + dy, str(day.day), fontsize=6.5, color=C[i], ha="center", path_effects=st(1.6), zorder=10, transform=PC)
L = lambda **k: Line2D([0], [0], **k)
mk = dict(color="none")
ax.legend(handles=[L(color=C[1], lw=1.9, label="Drifter 1 (2 Aug–3 Sep 2025)"), L(color=C[2], lw=1.9, label="Drifter 2 (2 Aug–15 Sep 2025)"),
    L(marker="*", markerfacecolor="#F1C40F", markeredgecolor="k", markersize=13, label="Deployment", **mk),
    L(marker="s", markerfacecolor="#555", markeredgecolor="white", markersize=8, label="Final position", **mk),
    L(marker="o", markerfacecolor="#FFEB3B", markeredgecolor="k", markersize=9, label="Restart location", **mk),
    L(marker="o", markerfacecolor="gray", markeredgecolor="white", markersize=6, label="Every 5 days (day of month)", **mk)],
    loc="lower left", fontsize=7.8, framealpha=.95)
ax = axes[1]
for i in (1, 2):
    ax.plot(m[i].lon, m[i].lat, color=C[i], lw=1.6, ls=(0, (5, 2)), zorder=6, transform=PC)
    ax.scatter(m[i].lon.iloc[-1], m[i].lat.iloc[-1], marker="^", s=58, c=C[i], edgecolor="white", linewidth=.8, zorder=8, transform=PC)
ax.legend(handles=[L(color=C[1], lw=1.9, label="Drifter 1, observed"), L(color=C[1], lw=1.6, ls=(0, (5, 2)), label="Drifter 1, modelled"),
    L(color=C[2], lw=1.9, label="Drifter 2, observed"), L(color=C[2], lw=1.6, ls=(0, (5, 2)), label="Drifter 2, modelled"),
    L(marker="s", markerfacecolor="#555", markeredgecolor="white", markersize=8, label="Observed final position", **mk),
    L(marker="^", markerfacecolor="#555", markeredgecolor="white", markersize=8, label="Modelled final position", **mk)],
    loc="lower left", fontsize=7.8, framealpha=.95)
cb = fig.colorbar(cf, ax=axes, shrink=.6, pad=.015); cb.set_label("Depth (m)")
fig.savefig("figure_scripts/drafts/fig1_two_maps_DRAFT.png", dpi=300)
print("saved; model ends", [(str(m[i].time.iloc[-1]), round(m[i].lon.iloc[-1], 2), round(m[i].lat.iloc[-1], 2)) for i in (1, 2)])
