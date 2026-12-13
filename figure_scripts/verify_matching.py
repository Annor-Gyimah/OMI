"""Nearest-hour matching versus interpolating the model track to each fix time."""
import sys
sys.path.insert(0, r"C:\Users\Annorion\Desktop\ANALYSIS\OMI\figure_scripts")
from core import *
import pickle

P = pickle.load(open("restart_currents_only/reanalysis_runs.pkl", "rb"))
base, be, W = P["base"], P["be"], P["W"]


def match_lin(track, drid, t0=None):
    g = OBS[OBS.ID == drid]
    if t0 is not None:
        g = g[g.time >= t0]
    g = g[(g.time >= track.time.iloc[0]) & (g.time <= track.time.iloc[-1])].reset_index(drop=True)
    x = track.time.astype("datetime64[ns]").astype("int64")
    q = g.time.astype("datetime64[ns]").astype("int64")
    j = g[["time", "lat", "lon"]].copy()
    j["lat_m"], j["lon_m"] = np.interp(q, x, track.lat), np.interp(q, x, track.lon)
    j["sep"] = hav(j.lat, j.lon, j.lat_m, j.lon_m)
    return j


for i in (1, 2):
    a, b = be[i], match_lin(base[i], i)
    t0 = a.time.iloc[0]
    for nm, j in (("nearest", a), ("interp ", b)):
        h = hourly(j, t0)
        r = ((h.shift(-24) - h) / 86.4).dropna()
        L = {k: round(float(j.sep.iloc[((j.time - t0).dt.total_seconds() / 3600 - k).abs().argmin()]), 1) for k in (6, 12, 24, 48, 72)}
        ri = (j.sep.diff() / (j.time.diff().dt.total_seconds() / 3600))[j.time < "2025-08-14 20:00"].dropna()
        print("D%d %s" % (i, nm), L, "mean %.2f med %.2f max %.2f | 1d peak %.3f at +%dh | inst 1-99%% %.2f..%.2f ext %.2f %.2f sd %.2f" % (
            h.mean(), h.median(), j.sep.max(), r.max(), r.idxmax(), ri.quantile(.01), ri.quantile(.99), ri.min(), ri.max(), ri.std()))
    print("   max |sep diff| on hourly grid %.2f km" % np.abs(hourly(a, t0) - hourly(b, t0)).max(), "max fix diff %.2f" % np.abs(a.sep.values[:len(b)] - b.sep.values).max())
    h = hourly(b, t0)
    r = ((h.shift(-24) - h) / 24).dropna()
    print("   share of all hours with one-day rate > 0.3 km/h: %.0f%%" % (100 * (r > .3).mean()))
for i, t in ((1, "2025-08-14 17:00:19"), (2, "2025-08-06 19:30:17")):
    g = OBS[OBS.ID == i]
    r0 = g[g.time == pd.Timestamp(t)].iloc[0]
    tr = run(r0.time, r0.lon, r0.lat, r0.time + pd.Timedelta("13D"))
    o = match_lin(base[i], i)
    o = o[o.time >= r0.time].reset_index(drop=True)
    O, R = hourly(o, r0.time), hourly(match_lin(tr, i, r0.time), r0.time)
    print("restart D%d interp: sep0 %.1f mean5 %.1f -> %.1f (%+.1f%%) 1/3/5/12 d orig %s rest %s regain %d h" % (
        i, O[0], O.loc[:120].mean(), R.loc[:120].mean(), 100 * (R.loc[:120].mean() / O.loc[:120].mean() - 1),
        [round(O[24 * k], 1) for k in (1, 3, 5, 12)], [round(R[24 * k], 1) for k in (1, 3, 5, 12)], (R >= O[0]).idxmax()))
for i in (1, 2):
    w = match_lin(W[(.01, 0, i)][0], i)
    e = w.time.max()
    b = match_lin(base[i], i)
    b = b[b.time <= e]
    print("Table3 D%d interp to %s: %.2f -> %.2f" % (i, e, hourly(b, OBS[OBS.ID == i].time.iloc[0]).mean(), hourly(w, OBS[OBS.ID == i].time.iloc[0]).mean()))
