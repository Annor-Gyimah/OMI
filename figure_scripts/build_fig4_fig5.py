"""Figure 4 (depth during the divergence episodes) and Figure 5 (modelled and observed currents at the restart times)."""
import sys
sys.path.insert(0, r"C:\Users\Annorion\Desktop\ANALYSIS\OMI\figure_scripts")
from core import *
import pickle
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
import cartopy.crs as ccrs
import cartopy.feature as cfeature

PC = ccrs.PlateCarree()
RS = {1: pd.Timestamp("2025-08-14 17:00:19"), 2: pd.Timestamp("2025-08-06 19:30:17")}
be = pickle.load(open("restart_currents_only/reanalysis_runs.pkl", "rb"))["be"]
o = {i: OBS[OBS.ID == i].reset_index(drop=True) for i in (1, 2)}
plt.rcParams["font.family"] = "DejaVu Sans"
plt.rcParams["font.size"] = 11
LAND = cfeature.NaturalEarthFeature("physical", "land", "10m", edgecolor="none", facecolor="#D9C9A3")


def deco(ax, left=True):
    ax.add_feature(LAND, zorder=4)
    ax.add_feature(cfeature.COASTLINE.with_scale("10m"), linewidth=.8, edgecolor="#7A6B4F", zorder=5)
    gl = ax.gridlines(draw_labels=True, linewidth=.5, color="#9BB4C4", alpha=.5, linestyle=":")
    gl.top_labels = gl.right_labels = False
    gl.left_labels = left
    gl.xlabel_style = gl.ylabel_style = {"size": 10.5}


# ---------------- Figure 4
gb = xr.open_dataset("gebco_2025_n6.68_s-4.688_w-12.773_e9.844.nc").elevation.sel(lat=slice(5.1, 6.7), lon=slice(-.1, 4.6)).load()
ocean = np.where(gb.values < 0, -gb.values, np.nan)
CMAP = LinearSegmentedColormap.from_list("b", ["#eef6fb", "#d3e8f4", "#a9d1e8", "#7bb8dc", "#529fd0", "#2f7fb8", "#1c5f96"])
fig = plt.figure(figsize=(13, 5.6))
ax = fig.add_axes([.06, .16, .80, .80], projection=PC)
ax.set_extent((0, 4.5, 5.15, 6.7), crs=PC)
cf = ax.contourf(gb.lon, gb.lat, ocean, levels=[0, 50, 200, 500, 1000, 1500, 2000, 3000], cmap=CMAP, extend="max", transform=PC, zorder=1)
deco(ax)
norm = Normalize(0, 1.5)
TXT = {1: (3.45, 6.17), 2: (1.35, 5.38)}
for i in (1, 2):
    g = be[i]
    t0 = o[i].time.iloc[0]
    h = hourly(g, t0)
    r = (h.shift(-24) - h) / 24
    tt = t0 + pd.to_timedelta(h.index, unit="h")
    hh = (o[i].time - t0).dt.total_seconds() / 3600
    la, lo = np.interp(h.index, hh, o[i].lat), np.interp(h.index, hh, o[i].lon)
    z = -gb.interp(lat=xr.DataArray(la), lon=xr.DataArray(lo)).values
    c = pd.DataFrame(dict(t=tt, r=r.values, la=la, lo=lo, z=z))
    c = c[(abs(c.t - RS[i]) <= pd.Timedelta("24h")) & (c.r > .3)]
    ax.plot(c.lo, c.la, color="k", lw=1.6, zorder=6, transform=PC)
    for k, m in ((c.r.idxmax(), "^"), (c.r.idxmin(), "o")):
        ax.scatter(c.lo[k], c.la[k], marker=m, s=170, c=[c.r[k]], cmap="Reds", norm=norm, edgecolor="k", linewidth=1.1, zorder=8, transform=PC)
    print("Fig4 D%d n %d depth %.0f-%.0f max %.2f min %.2f" % (i, len(c), c.z.min(), c.z.max(), c.r.max(), c.r.min()))
    ax.annotate("Drifter %d, %s\nn = %d hours\n%s–%s m" % (i, {1: "14–15 August", 2: "5–7 August"}[i], len(c), format(round(c.z.min()), ","), format(round(c.z.max()), ",")),
                xy=(c.lo.median(), c.la.median()), xytext=TXT[i], transform=PC, fontsize=10.5, ha="left", va="center", zorder=9,
                bbox=dict(boxstyle="round,pad=.3", fc="white", ec="#555", alpha=.95), arrowprops=dict(arrowstyle="-", color="k", lw=1))
ax.legend(handles=[Line2D([0], [0], marker="^", color="none", markerfacecolor="#B0B0B0", markeredgecolor="k", markersize=12, label="Highest rate in cluster"),
                   Line2D([0], [0], marker="o", color="none", markerfacecolor="#B0B0B0", markeredgecolor="k", markersize=12, label="Lowest rate in cluster"),
                   Line2D([0], [0], color="k", lw=1.6, label="Drifter track during cluster")], loc="upper left", framealpha=.95, labelspacing=.9, borderpad=.7)
p = ax.get_position()
cb = fig.colorbar(cf, cax=fig.add_axes([.875, p.y0, .013, p.height]))
cb.set_label("Water depth (m)")
sm = plt.cm.ScalarMappable(norm=norm, cmap="Reds")
cb = fig.colorbar(sm, cax=fig.add_axes([.955, p.y0, .013, p.height]))
cb.set_label("One-day separation rate (km/h)")
fig.savefig("MODIFIED FIGURES/fig4_bathymetry_events.png", dpi=350, bbox_inches="tight")
plt.close(fig)

# ---------------- Figure 5
t, y, x, A = CM
fig, axes = plt.subplots(1, 2, figsize=(15, 7.6), subplot_kw={"projection": PC})
fig.subplots_adjust(left=.05, right=.99, top=.93, bottom=.17, wspace=.12)
for ax, i, lab in zip(axes, (1, 2), "ab"):
    r0 = o[i].iloc[(o[i].time - RS[i]).abs().argmin()]
    ext = (r0.lon - 1, r0.lon + 1, r0.lat - 1, r0.lat + 1)
    ax.set_extent(ext, crs=PC)
    ax.add_feature(cfeature.OCEAN.with_scale("10m"), facecolor="#f4f9fc", zorder=0)
    deco(ax)
    s = sec(RS[i])
    k = np.searchsorted(t, s, "right") - 1
    w = (s - t[k]) / (t[k + 1] - t[k])
    U, V = [(1 - w) * B[k] + w * B[k + 1] for B in A]
    js, is_ = (y >= ext[2]) & (y <= ext[3]), (x >= ext[0]) & (x <= ext[1])
    X, Y = np.meshgrid(x[is_][::2], y[js][::2])
    q = ax.quiver(X, Y, U[np.ix_(js, is_)][::2, ::2], V[np.ix_(js, is_)][::2, ::2], scale=8, width=.0035, color="#1565C0", zorder=6, transform=PC)
    g = o[i][abs(o[i].time - RS[i]) <= pd.Timedelta("36h")]
    ax.plot(g.lon, g.lat, color="k", lw=2, zorder=7, transform=PC)
    th = pd.date_range((RS[i] - pd.Timedelta("36h")).ceil("h"), (RS[i] + pd.Timedelta("36h")).floor("h"), freq="1h")
    f = lambda c: np.interp(th.astype("int64"), o[i].time.astype("datetime64[ns]").astype("int64"), o[i][c])
    la, lo = f("lat"), f("lon")
    u, v = np.gradient(lo) * 111320 * np.cos(np.radians(la)) / 3600, np.gradient(la) * 111132 / 3600
    ax.quiver(lo[::6], la[::6], u[::6], v[::6], scale=8, width=.0042, color="#C62828", zorder=8, transform=PC)
    ax.scatter(r0.lon, r0.lat, s=110, c="yellow", edgecolor="k", zorder=9, transform=PC)
    ax.set_title("Drifter %d, %s UTC" % (i, {1: "14 August 2025, 17:00", 2: "6 August 2025, 19:30"}[i]), fontsize=12)
    ax.quiverkey(q, .80, -.09, .5, "0.5 m/s (both)", labelpos="E", coordinates="axes")
    ax.text(.015, .985, "(%s)" % lab, transform=ax.transAxes, fontsize=16, fontweight="bold", va="top", zorder=20, bbox=dict(boxstyle="round,pad=.2", fc="white", ec="#9BB4C4"))
    ins = ax.inset_axes([.60, .755, .39, .235], projection=PC)
    ins.set_extent((-1, 6, 3.6, 7), crs=PC)
    ins.add_feature(cfeature.OCEAN.with_scale("10m"), facecolor="#eaf4fb", zorder=0)
    ins.add_feature(LAND, zorder=3)
    ins.add_feature(cfeature.COASTLINE.with_scale("10m"), linewidth=.5, edgecolor="#7A6B4F", zorder=4)
    ins.plot(o[i].lon, o[i].lat, color="k", lw=.8, zorder=5, transform=PC)
    a, b, c, d = ext
    ins.plot([a, b, b, a, a], [c, c, d, d, c], color="red", lw=1.3, zorder=6, transform=PC)
fig.legend(handles=[Line2D([0], [0], color="#1565C0", lw=2, label="CMEMS current"), Line2D([0], [0], color="#C62828", lw=2, label="Observed drifter velocity (every 6 h)"),
                    Line2D([0], [0], color="k", lw=2, label="Drifter track, ±36 h"), Line2D([0], [0], marker="o", color="none", markerfacecolor="yellow", markeredgecolor="k", markersize=10, label="Restart location")],
           loc="lower center", ncol=4, frameon=False, fontsize=11.5, bbox_to_anchor=(.5, .02))
fig.savefig("MODIFIED FIGURES/fig5_shear_zone_14aug.png", dpi=350, bbox_inches="tight")
print("saved")
