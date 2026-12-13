"""Figure 1: (a) observed drifter tracks, (b) observed and modelled tracks, side by side."""
import sys
sys.path.insert(0, r"C:\Users\Annorion\Desktop\ANALYSIS\OMI\figure_scripts")
from core import *
import pickle
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import cartopy.crs as ccrs
import cartopy.feature as cfeature

PC = ccrs.PlateCarree()
EXT = (-0.5, 5.9, 3.7, 6.9)
C = {1: "#0A2540", 2: "#C0392B"}
base = pickle.load(open("restart_currents_only/reanalysis_runs.pkl", "rb"))["base"]
obs = {i: OBS[OBS.ID == i] for i in (1, 2)}
ds = xr.open_dataset("gebco_2025_n6.68_s-4.688_w-12.773_e9.844.nc").sel(lat=slice(3.6, 7), lon=slice(-0.6, 6))
ocean = np.where(ds.elevation.values < 0, -ds.elevation.values, np.nan)
LEV = [0, 50, 200, 500, 1000, 1500, 2000, 3000, 4000]
CMAP = LinearSegmentedColormap.from_list("b", ["#eef6fb", "#d3e8f4", "#a9d1e8", "#7bb8dc", "#529fd0", "#2f7fb8", "#1c5f96", "#0e3f6e", "#08284a"])
plt.rcParams["font.family"] = "DejaVu Sans"
plt.rcParams["font.size"] = 11


def st(w):
    return [pe.withStroke(linewidth=w, foreground="white")]


fig, axes = plt.subplots(1, 2, figsize=(17, 6.6), subplot_kw={"projection": PC})
fig.subplots_adjust(left=.045, right=.925, top=.95, bottom=.27, wspace=.10)
for ax, lab in zip(axes, "ab"):
    ax.set_extent(EXT, crs=PC)
    cf = ax.contourf(ds.lon, ds.lat, ocean, levels=LEV, cmap=CMAP, extend="max", transform=PC, zorder=1)
    ax.add_feature(cfeature.NaturalEarthFeature("physical", "land", "10m", edgecolor="none", facecolor="#D9C9A3"), zorder=4)
    ax.add_feature(cfeature.COASTLINE.with_scale("10m"), linewidth=.8, edgecolor="#7A6B4F", zorder=5)
    ax.add_feature(cfeature.BORDERS.with_scale("10m"), linestyle=":", linewidth=.6, edgecolor="#7A6B4F", zorder=5)
    gl = ax.gridlines(draw_labels=True, linewidth=.5, color="#9BB4C4", alpha=.5, linestyle=":", xlocs=range(0, 6), ylocs=np.arange(4, 7, .5))
    gl.top_labels = gl.right_labels = False
    gl.xlabel_style = gl.ylabel_style = {"size": 11}
    if lab == "b":
        gl.left_labels = False
    ax.plot([2.5, 2.5], EXT[2:], color="#37474F", ls="--", lw=1.1, zorder=5, transform=PC)
    ax.text(2.45, 6.76, "2.5°E", fontsize=11, ha="right", va="center", path_effects=st(2), zorder=7, transform=PC)
    ax.text(2.0, 4.15, "Gulf of Guinea", fontsize=14, style="italic", color="white", ha="center", zorder=7, transform=PC)
    ax.text(5.62, 5.02, "Niger\nDelta", fontsize=11, color="#5A4A2A", ha="center", va="center", zorder=9, transform=PC)
    ax.scatter([-.02], [5.55], s=28, c="k", zorder=9, transform=PC)
    ax.text(-.02, 5.65, "Accra", fontsize=11, ha="center", zorder=9, path_effects=st(2.2), transform=PC)
    for i in (1, 2):
        o = obs[i]
        ax.plot(o.lon, o.lat, color=C[i], lw=2.1, zorder=6, transform=PC)
        ax.scatter(o.lon.iloc[0], o.lat.iloc[0], marker="*", s=240, c="#F1C40F", edgecolor="k", linewidth=.7, zorder=8, transform=PC)
        ax.scatter(o.lon.iloc[-1], o.lat.iloc[-1], marker="s", s=62, c=C[i], edgecolor="white", linewidth=.9, zorder=8, transform=PC)
    ax.text(.015, .965, "(%s)" % lab, transform=ax.transAxes, fontsize=16, fontweight="bold", va="top", zorder=20,
            bbox=dict(boxstyle="round,pad=.2", fc="white", ec="#9BB4C4"))

ax = axes[0]
ax.scatter([2.7551, .5441], [6.0075, 5.5313], s=95, facecolor="#FFEB3B", edgecolor="k", zorder=9, transform=PC)
# label offsets in degrees, keyed by (drifter, month, day); defaults sit above (D1) or below (D2) the track
OFF = {(2, 8, 30): (.24, -.02), (2, 9, 5): (-.17, -.03), (2, 9, 10): (-.03, -.13), (2, 9, 15): (0, .12), (1, 8, 15): (.10, .10),
       (1, 8, 30): (.15, .0), (1, 8, 20): (.17, -.02), (1, 8, 25): (.15, .05), (2, 8, 10): (0, -.13)}
for i, dy in ((1, .08), (2, -.13)):
    for day in pd.date_range(obs[i].time.min().normalize(), obs[i].time.max().normalize()):
        if day.day % 5 == 0:
            k = (obs[i].time - day).abs().idxmin()
            r = obs[i].loc[k]
            if abs((r.time - day).total_seconds()) > 6 * 3600:
                continue
            dx, d = OFF.get((i, day.month, day.day), (0, dy))
            ax.scatter(r.lon, r.lat, s=26, c=C[i], edgecolor="white", linewidth=.6, zorder=10, transform=PC)
            ax.text(r.lon + dx, r.lat + d, str(day.day), fontsize=9.5, color=C[i], ha="center", va="center", path_effects=st(2.2), zorder=11, transform=PC)


def L(**k):
    return Line2D([0], [0], **k)


M = dict(color="none")
axes[0].legend(handles=[
    L(color=C[1], lw=2.1, label="Drifter 1 (2 Aug–3 Sep 2025)"), L(color=C[2], lw=2.1, label="Drifter 2 (2 Aug–15 Sep 2025)"),
    L(marker="*", markerfacecolor="#F1C40F", markeredgecolor="k", markersize=15, label="Deployment", **M),
    L(marker="s", markerfacecolor="#555", markeredgecolor="white", markersize=9, label="Final position", **M),
    L(marker="o", markerfacecolor="#FFEB3B", markeredgecolor="k", markersize=10, label="Restart location", **M),
    L(marker="o", markerfacecolor="gray", markeredgecolor="white", markersize=7, label="Every 5 days (day of month)", **M)],
    loc="upper center", bbox_to_anchor=(.5, -.10), ncol=2, fontsize=11, frameon=False)
ax = axes[1]
for i in (1, 2):
    m = base[i]
    ax.plot(m.lon, m.lat, color=C[i], lw=1.9, ls=(0, (4, 1.6)), zorder=6, transform=PC)
    ax.scatter(m.lon.iloc[-1], m.lat.iloc[-1], marker="^", s=75, c=C[i], edgecolor="white", linewidth=.9, zorder=8, transform=PC)
ax.legend(handles=[
    L(color=C[1], lw=2.1, label="Drifter 1, observed"), L(color=C[2], lw=2.1, label="Drifter 2, observed"),
    L(color=C[1], lw=1.9, ls=(0, (4, 1.6)), label="Drifter 1, modelled"), L(color=C[2], lw=1.9, ls=(0, (4, 1.6)), label="Drifter 2, modelled"),
    L(marker="s", markerfacecolor="#555", markeredgecolor="white", markersize=9, label="Final position, observed", **M),
    L(marker="^", markerfacecolor="#555", markeredgecolor="white", markersize=10, label="Final position, modelled", **M)],
    loc="upper center", bbox_to_anchor=(.5, -.10), ncol=3, fontsize=11, frameon=False)
p = axes[1].get_position()
cax = fig.add_axes([.94, p.y0, .011, p.height])
cb = fig.colorbar(cf, cax=cax)
cb.set_label("Depth (m)", fontsize=11)
fig.savefig("MODIFIED FIGURES/fig1_tracks.png", dpi=350, bbox_inches="tight")
print("saved")
