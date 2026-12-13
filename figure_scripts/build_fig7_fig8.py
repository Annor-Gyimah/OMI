"""Figures 7a/7b (Niger Delta front test) and 8 (shelf random-walk test), replotted from saved model-only trajectories."""
import os
os.chdir(r"C:\Users\Annorion\Desktop\ANALYSIS\OMI")

import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import cartopy.crs as ccrs
import cartopy.feature as cfeature

PC = ccrs.PlateCarree()
obs = pd.read_csv("drifter_cleaned_noShip.csv", parse_dates=["time"])
d1, d2 = obs[obs.ID == 1].sort_values("time"), obs[obs.ID == 2].sort_values("time")
front = pd.read_csv("niger_delta_tests/niger_delta_front_particles.csv", parse_dates=["time"])
shelf = pd.read_csv("niger_delta_tests/shelf_random_walk_particles.csv", parse_dates=["time"])

PARTICLE_COLORS = {"0": "#F1C40F", "1": "#E67E22", "2": "#2980B9", "3": "#8E44AD",
                   "4": "#7F8C8D", "5": "#1B5E20", "6": "#6D4C41", "7": "#66BB6A"}
DEPLOY_COLORS = {"deploy_1": "#0A2540", "deploy_2": "#C0392B"}
DEPLOY_LABELS = {"deploy_1": "Drifter 1 deployment particle", "deploy_2": "Drifter 2 deployment particle"}
plt.rcParams["font.family"] = "DejaVu Sans"

def base_map(ax, extent):
    ax.set_extent(extent, crs=PC)
    ax.add_feature(cfeature.NaturalEarthFeature("physical", "land", "10m", edgecolor="none", facecolor="#D9C9A3"), zorder=3)
    ax.add_feature(cfeature.COASTLINE.with_scale("10m"), linewidth=0.8, edgecolor="#7A6B4F", zorder=4)
    ax.add_feature(cfeature.OCEAN.with_scale("10m"), facecolor="#f4f9fc", zorder=0)
    gl = ax.gridlines(draw_labels=True, linewidth=0.5, color="#9BB4C4", alpha=0.5, linestyle=":")
    gl.top_labels = gl.right_labels = False

def panel_label(ax, lab):
    ax.text(0.015, 0.985, lab, transform=ax.transAxes, fontsize=15, fontweight="bold", va="top", ha="left",
            zorder=20, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#9BB4C4", alpha=0.95))

def front_panel(extent, out, title, lab, figsize):
    fig = plt.figure(figsize=figsize)
    ax = plt.axes(projection=PC)
    base_map(ax, extent)
    ax.plot(d1.lon, d1.lat, color="#0A2540", lw=1.2, alpha=0.55, zorder=5, transform=PC)
    ax.plot(d2.lon, d2.lat, color="#C0392B", lw=1.2, alpha=0.55, zorder=5, transform=PC)
    handles = [Line2D([0], [0], color="#0A2540", lw=1.2, alpha=0.55, label="Drifter 1 (observed)"),
               Line2D([0], [0], color="#C0392B", lw=1.2, alpha=0.55, label="Drifter 2 (observed)")]
    fan = front[front.kind == "fan"]
    for pid, g in fan.groupby("particle"):
        c = PARTICLE_COLORS[str(pid)]
        tag = "N" if g.group.iloc[0] == "northward-going" else "S"
        ax.plot(g.lon, g.lat, color=c, lw=1.6, zorder=7, transform=PC)
        ax.scatter([g.lon.iloc[0]], [g.lat.iloc[0]], color=c, s=40, edgecolor="k", linewidth=0.5, zorder=8, transform=PC)
        handles.append(Line2D([0], [0], color=c, lw=1.6, label=f"{tag}: release {g.start_lon.iloc[0]:.1f}°E, {g.start_lat.iloc[0]:.1f}°N"))
    for pid, g in front[front.kind == "deployment"].groupby("particle"):
        c = DEPLOY_COLORS[pid]
        ax.plot(g.lon, g.lat, color=c, lw=2.0, ls=(0, (5, 2)), zorder=9, transform=PC)
        ax.scatter([g.lon.iloc[0]], [g.lat.iloc[0]], color=c, marker="^", s=70, edgecolor="k", linewidth=0.7, zorder=10, transform=PC)
        handles.append(Line2D([0], [0], color=c, lw=2.0, ls=(0, (5, 2)), label=DEPLOY_LABELS[pid]))
    ax.scatter([2.6], [6.0], marker="*", s=200, color="gold", edgecolor="k", linewidth=0.8, zorder=11, transform=PC)
    handles.append(Line2D([0], [0], marker="*", color="none", markerfacecolor="gold", markeredgecolor="k",
                          markersize=13, label="Track divergence point (2.6°E, 6.0°N)"))
    ax.legend(handles=handles, loc="lower left", fontsize=7, framealpha=0.95, ncol=2)
    ax.set_title(title, fontsize=11)
    panel_label(ax, lab)
    plt.tight_layout()
    fig.savefig(out, dpi=400, bbox_inches="tight")
    plt.close(fig)
    print("saved", out)

front_panel((1.3, 3.8, 3.8, 6.6), "MODIFIED FIGURES/fig7a_front_test_shear_zone.png",
            "Model-only particles released 10 Aug 2025 (CMEMS currents only):\ndivergence region", "(a)", (9, 7))
front_panel((-1.0, 6.5, 3.5, 7.0), "MODIFIED FIGURES/fig7b_front_test_full_region.png",
            "Model-only particles released 10 Aug 2025 (CMEMS currents only):\nfull study region", "(b)", (11, 6.2))

# Figure 8
fig = plt.figure(figsize=(8, 7))
ax = plt.axes(projection=PC)
base_map(ax, (3.8, 5.5, 5.0, 6.8))
tangle = d2[(d2.lon >= 4.3) & (d2.lon <= 4.8)]
ax.plot(d2.lon, d2.lat, color="#C0392B", lw=1.0, alpha=0.4, zorder=5, transform=PC)
ax.plot(tangle.lon, tangle.lat, color="#C0392B", lw=2.0, zorder=6, transform=PC)
cmap = plt.cm.viridis
n = shelf.particle.nunique()
for i, g in shelf.groupby("particle"):
    c = cmap(i / max(n - 1, 1) * 0.9)
    ax.plot(g.lon, g.lat, color=c, lw=1.5, zorder=7, transform=PC)
    ax.scatter([g.lon.iloc[0]], [g.lat.iloc[0]], color=c, s=40, edgecolor="k", linewidth=0.5, zorder=8, transform=PC)
handles = [Line2D([0], [0], color="#C0392B", lw=1.0, alpha=0.4, label="Drifter 2 (full observed track)"),
           Line2D([0], [0], color="#C0392B", lw=2.0, label="Drifter 2 (4.3\u20134.8°E segment)"),
           Line2D([0], [0], color=cmap(0.45), lw=1.5, label="Model-only particles (10)"),
           Line2D([0], [0], marker="o", color="none", markerfacecolor="#BBBBBB", markeredgecolor="k",
                  markersize=7, label="Release positions")]
ax.legend(handles=handles, loc="lower left", fontsize=8, framealpha=0.95)
ax.set_title("Model-only particles released 26 Aug 2025 in Drifter 2's shelf region\n(14-day run, CMEMS currents only)", fontsize=11)
plt.tight_layout()
fig.savefig("MODIFIED FIGURES/fig8_shelf_random_walk.png", dpi=400, bbox_inches="tight")
plt.close(fig)
print("saved fig8")
