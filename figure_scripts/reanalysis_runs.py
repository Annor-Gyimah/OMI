"""Validate the integrator on the baseline, then rerun restarts and windage with linear time interpolation."""
import sys
sys.path.insert(0, r"C:\Users\Annorion\Desktop\ANALYSIS\OMI\figure_scripts")
from core import *
import pickle

pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 40)

print("== A. VALIDATE against rk4_outputs")
ref = pd.read_csv("rk4_outputs/modeled_tracks_rk4.csv", parse_dates=["time"])
refe = pd.read_csv("rk4_outputs/errors_rk4.csv", parse_dates=["time"])
base, be = {}, {}
for i in (1, 2):
    g = OBS[OBS.ID == i]
    base[i] = run(g.time.iloc[0], g.lon.iloc[0], g.lat.iloc[0], g.time.iloc[-1])
    a = ref[ref.ID == i].reset_index(drop=True)
    n = min(len(a), len(base[i]))
    be[i] = match(base[i], i)
    b = base[i].iloc[:n]
    print(i, "steps", len(a), len(base[i]), "max track diff km %.4f" % hav(a.lat[:n].values, a.lon[:n].values, b.lat.values, b.lon.values).max(),
          "fixes", len(be[i]))
for i in (1, 2):
    h = hourly(be[i], be[i].time.iloc[0])
    print("  D%d hourly mean %.2f median %.2f max %.2f" % (i, h.mean(), h.median(), be[i].sep.max()))

print("== B. RESTARTS, currents only, linear in time")
T = [(1, "2025-08-14 " + x) for x in ("18:10:18", "18:00:19", "17:50:18", "17:40:17", "17:30:16", "17:20:17", "17:12:20", "17:00:19", "16:50:18", "16:40:17")]
T += [(2, "2025-08-06 " + x) for x in ("19:30:17", "18:30:15", "20:30:20", "10:30:15", "21:30:16", "11:30:17", "12:30:18", "13:30:14")]
T += [(2, "2025-08-08 10:00:15"), (2, "2025-08-08 09:50:38")]
rows, series = [], {}
for i, t in T:
    g = OBS[OBS.ID == i]
    r0 = g[g.time == pd.Timestamp(t)]
    assert len(r0) == 1, t
    r0 = r0.iloc[0]
    tr = run(r0.time, r0.lon, r0.lat, g.time.iloc[-1])
    rm = match(tr, i, r0.time)
    om = be[i][be[i].time >= r0.time].reset_index(drop=True)
    Rh, Oh = hourly(rm, r0.time), hourly(om, r0.time)
    series[(i, t)] = (Oh, Rh, tr)
    d = dict(ID=i, t=t, lat=r0.lat, lon=r0.lon, dur_d=(tr.time.iloc[-1] - tr.time.iloc[0]).total_seconds() / 86400,
             end_t=str(tr.time.iloc[-1]), end_lon=tr.lon.iloc[-1], end_lat=tr.lat.iloc[-1], sep0=Oh[0])
    if Rh.index[-1] >= 120:
        hh = min(Rh.index[-1], Oh.index[-1])
        for D in (1, 2, 3, 5, 8, 12):
            if 24 * D <= hh:
                d["o%d" % D], d["r%d" % D] = Oh[24 * D], Rh[24 * D]
        d["om5"], d["rm5"] = Oh.loc[:120].mean(), Rh.loc[:120].mean()
        d["chg"] = 100 * (d["rm5"] / d["om5"] - 1)
        d["regain_h"] = int((Rh >= Oh[0]).idxmax())
        d["full_d"], d["o_full"], d["r_full"] = hh / 24, Oh.loc[:hh].mean(), Rh.loc[:hh].mean()
    rows.append(d)
D = pd.DataFrame(rows)
print(D[["ID", "t", "dur_d", "sep0", "om5", "rm5", "chg", "o5", "r5", "regain_h"]].round(2).to_string())
for k in (7, 10):
    print(D.loc[k].dropna().to_string(), "\n")
print("8 Aug ends:", D.loc[18:19, ["t", "dur_d", "end_t", "end_lon", "end_lat"]].to_string())
t, y, x, A = CM
for k in (18, 19):
    lo, la = D.loc[k, "end_lon"], D.loc[k, "end_lat"]
    j, i = np.searchsorted(y, la) - 1, np.searchsorted(x, lo) - 1
    print("  masked cells (rows = lat)", np.isnan(A[0][100, j:j + 3, i:i + 2]).tolist(), y[j:j + 3].round(3), x[i:i + 2].round(3))

print("== C. WINDAGE, linear in time")
W = {}
for al in (0.0, .0025, .005, .0075, .010, .015, .018, .020, .025, .030):
    for th in ((0,) if al == 0 else (0, 10, 15)):
        for i in (1, 2):
            g = OBS[OBS.ID == i]
            tr = base[i] if al == 0 else run(g.time.iloc[0], g.lon.iloc[0], g.lat.iloc[0], g.time.iloc[-1], al, th)
            W[(al, th, i)] = (tr, match(tr, i))


def wm(j, i, tend=None):
    q = j if tend is None else j[j.time <= tend]
    return hourly(q, OBS[OBS.ID == i].time.iloc[0]).mean()


cfg = sorted({(k[0], k[1]) for k in W})
for name, lo in (("18 paper configs", .01), ("all incl. small alpha", .0001)):
    ce = {i: min(W[(a, th, i)][1].time.max() for a, th in cfg if a >= lo) for i in (1, 2)}
    print(name, "common end", ce[1], ce[2])
    q = []
    for a, th in cfg:
        z = [wm(W[(a, th, i)][1], i, ce[i]) for i in (1, 2)]
        q.append((np.mean(z), a, th, z[0], z[1]))
    for z in sorted(q)[:12]:
        print("   mean %.2f alpha %.4f theta %d  D1 %.2f D2 %.2f" % z)
for k in sorted(W):
    if k[0]:
        tr = W[k][0]
        print("   ", k, "ends", tr.time.iloc[-1], round(tr.lon.iloc[-1], 2), round(tr.lat.iloc[-1], 2))
print("Table 3")
for i in (1, 2):
    e = W[(.01, 0, i)][1].time.max()
    b, w = wm(be[i], i, e), wm(W[(.01, 0, i)][1], i, e)
    print("  D%d to %s: base %.2f wind %.2f (%+.1f%%)" % (i, e, b, w, 100 * (w / b - 1)))
print("windage headline restarts, linear")
for i, t0 in ((1, "2025-08-14 17:00:19"), (2, "2025-08-06 19:30:17")):
    g = OBS[OBS.ID == i]
    r0 = g[g.time == pd.Timestamp(t0)].iloc[0]
    tr = run(r0.time, r0.lon, r0.lat, g.time.iloc[-1], .01, 0)
    rm = match(tr, i, r0.time)
    o = W[(.01, 0, i)][1]
    o = o[o.time >= r0.time].reset_index(drop=True)
    Rh, Oh = hourly(rm, r0.time), hourly(o, r0.time)
    h = min(Rh.index[-1], Oh.index[-1])
    print("  D%d shared %.2f d orig0 %.1f orig_end %.1f rest_end %.1f means %.1f -> %.1f; restart ends %s (%.2f,%.2f)" % (
        i, h / 24, Oh[0], Oh[h], Rh[h], Oh.loc[:h].mean(), Rh.loc[:h].mean(), tr.time.iloc[-1], tr.lon.iloc[-1], tr.lat.iloc[-1]))
D.to_csv("restart_currents_only/restart_linear_all20.csv", index=False)
pickle.dump(dict(series=series, base=base, be=be, W=W), open("restart_currents_only/reanalysis_runs.pkl", "wb"))
