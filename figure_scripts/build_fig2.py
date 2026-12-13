"""Figure 2: a) separation, b) one-day growth rate, c) speed difference, d) distance between the two drifters."""
import sys
sys.path.insert(0, r"C:\Users\Annorion\Desktop\ANALYSIS\OMI\figure_scripts")
from core import *
import pickle
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

C = {1: "#0A2540", 2: "#C0392B"}
K = pickle.load(open("restart_currents_only/reanalysis_runs.pkl", "rb"))
base, be = K["base"], K["be"]
T0 = {i: OBS[OBS.ID == i].time.iloc[0] for i in (1, 2)}
D0 = T0[1]


def at(df, t, c):
    return np.interp(t.astype("int64"), df.time.astype("datetime64[ns]").astype("int64"), df[c])


def day(t):
    return (t - D0).total_seconds() / 86400


plt.rcParams["font.family"] = "DejaVu Sans"
plt.rcParams["font.size"] = 10.5
fig, ax = plt.subplots(4, 1, figsize=(9.5, 13), sharex=True)
for i in (1, 2):
    h = hourly(be[i], T0[i])
    t = T0[i] + pd.to_timedelta(h.index, unit="h")
    ax[0].plot(day(t), h, color=C[i], lw=1.5, label="Drifter %d" % i)
    r = (h.shift(-24) - h) / 86.4
    ax[1].plot(day(t), r, color=C[i], lw=1.4)
    g = OBS[OBS.ID == i]
    th = pd.date_range(T0[i], g.time.iloc[-1], freq="1h")

    def sp(df):
        la, lo = at(df, th, "lat"), at(df, th, "lon")
        return np.hypot(np.diff(lo) * 111320 * np.cos(np.radians(la[1:])), np.diff(la) * 111132) / 3600
    ax[2].plot(day(th[1:]), sp(g) - sp(base[i]), color=C[i], lw=1.0, alpha=.9)
o = {i: OBS[OBS.ID == i] for i in (1, 2)}
t = pd.date_range(max(T0.values()), min(o[i].time.iloc[-1] for i in (1, 2)), freq="1h")
ax[3].plot(day(t), hav(at(o[1], t, "lat"), at(o[1], t, "lon"), at(o[2], t, "lat"), at(o[2], t, "lon")), color="k", lw=1.5, label="Observed drifters")
ax[3].plot(day(t), hav(at(base[1], t, "lat"), at(base[1], t, "lon"), at(base[2], t, "lat"), at(base[2], t, "lon")), color="#6C757D", lw=1.5, ls="--", label="Modelled counterparts")
for a, yl in zip(ax, ["Separation between\ndrifter and model (km)", "One-day growth rate of\nseparation (m/s)", "Speed difference,\ndrifter − model (m/s)", "Distance between\nthe two drifters (km)"]):
    a.set_ylabel(yl)
    a.grid(True, ls="--", alpha=.4)
for a in ax[1:3]:
    a.axhline(0, color="k", lw=.8)
    a.set_ylim(-.5, .5)
lo, hi = min(l.get_ydata().min() for l in ax[2].lines[:2]), max(l.get_ydata().max() for l in ax[2].lines[:2])
ax[2].set_ylim(-.65, .65)
ax[0].set_ylim(0, 175)
ax[3].set_ylim(0, 190)
ax[0].legend(loc="upper left", ncol=2)
ax[3].legend(loc="upper right")
ax[3].set_xlabel("Days since deployment (17:00 UTC, 2 August 2025)")
for a, l in zip(ax, "abcd"):
    a.text(.985 if l in "ab" else .012, .95, "(%s)" % l, transform=a.transAxes, fontsize=14, fontweight="bold", va="top", ha="right" if l in "ab" else "left")
ax[0].set_xlim(-.5, 45)
top = ax[0].twiny()
top.set_xlim(ax[0].get_xlim())
d = pd.date_range("2025-08-05", "2025-09-15", freq="5D")
top.set_xticks([day(x) for x in d])
top.set_xticklabels(["%d %s" % (x.day, x.strftime("%b")) for x in d])
fig.align_ylabels(ax)
fig.tight_layout()
fig.savefig("MODIFIED FIGURES/fig2_separation_rate_speed.png", dpi=350, bbox_inches="tight")
print("saved; panel c range %.2f..%.2f" % (lo, hi))
