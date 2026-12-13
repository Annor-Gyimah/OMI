"""Recompute every remaining number quoted in the manuscript."""
import sys
sys.path.insert(0, r"C:\Users\Annorion\Desktop\ANALYSIS\OMI\figure_scripts")
from core import *
import pickle

P = pickle.load(open("restart_currents_only/reanalysis_runs.pkl", "rb"))
base, be, W = P["base"], P["be"], P["W"]
T0 = {i: OBS[OBS.ID == i].time.iloc[0] for i in (1, 2)}
RS = {1: pd.Timestamp("2025-08-14 17:00:19"), 2: pd.Timestamp("2025-08-06 19:30:17")}

print("== 1. WINDAGE small alpha, full record and 5-day restarts")
for a, th in [(0, 0), (.0025, 0), (.0025, 10), (.0025, 15), (.005, 0), (.005, 10), (.005, 15), (.0075, 0)]:
    z = []
    for i in (1, 2):
        j = be[i] if a == 0 else W[(a, th, i)][1]
        z += [hourly(j, T0[i]).mean(), (j.time.max() - T0[i]).total_seconds() / 86400]
    print("  alpha %.4f th %2d  D1 mean %.1f (%.1f d)  D2 mean %.1f (%.1f d)" % (a, th, *z))
for a, th in [(.0025, 0), (.005, 0), (.005, 10)]:
    for i in (1, 2):
        g = OBS[OBS.ID == i]
        r0 = g[g.time == RS[i]].iloc[0]
        rm = match(run(r0.time, r0.lon, r0.lat, r0.time + pd.Timedelta("6D"), a, th), i, r0.time)
        o = W[(a, th, i)][1]
        o = o[o.time >= r0.time].reset_index(drop=True)
        R, O = hourly(rm, r0.time), hourly(o, r0.time)
        h = min(120, R.index[-1], O.index[-1])
        print("  restart alpha %.4f th %d D%d over %.1f d: sep0 %.1f mean %.1f -> %.1f (%+.0f%%), end %.1f -> %.1f" % (
            a, th, i, h / 24, O[0], O.loc[:h].mean(), R.loc[:h].mean(), 100 * (R.loc[:h].mean() / O.loc[:h].mean() - 1), O[h], R[h]))

print("== 2. TRACK FACTS")
gb = xr.open_dataset("gebco_2025_n6.68_s-4.688_w-12.773_e9.844.nc").elevation.load()
def depth(la, lo):
    return -gb.interp(lat=xr.DataArray(np.asarray(la)), lon=xr.DataArray(np.asarray(lo))).values
for i in (1, 2):
    g = OBS[OBS.ID == i]
    z = depth(g.lat, g.lon)
    print("  D%d n %d %s -> %s (%.1f d) start (%.2f,%.2f) lon %.2f-%.2f lat %.2f-%.2f depth %.1f-%.0f, hours<50m %d" % (
        i, len(g), g.time.iloc[0], g.time.iloc[-1], (g.time.iloc[-1] - g.time.iloc[0]).total_seconds() / 86400, g.lat.iloc[0], g.lon.iloc[0],
        g.lon.min(), g.lon.max(), g.lat.min(), g.lat.max(), z.min(), z.max(), 0))
    dt = g.time.diff().dt.total_seconds() / 60
    m = dt.groupby(g.time.dt.floor("3h")).median()
    ch = [(str(k), round(v)) for (k, v), q in zip(m.items(), [None] + list(m.values[:-1])) if q is None or (np.isfinite(v) and np.isfinite(q) and abs(v - q) > 3)]
    print("     interval changes", ch[:8], "volts", g.Volts.iloc[0], g.Volts.iloc[-1])
    print("     fixes up to 14 Aug 20:30: %d of %d" % ((g.time < "2025-08-14 20:30").sum(), len(g)))
g = OBS[OBS.ID == 1].set_index("time")
print("  D1 lat 15-18 Aug range", g.loc["2025-08-16":"2025-08-18"].lat.min(), g.loc["2025-08-16":"2025-08-18"].lat.max(), "min", g.lat.min(), g.lat.idxmin())

print("== 3. SEPARATION")
for i in (1, 2):
    j = be[i]
    print("  D%d" % i, {L: round(float(j.sep.iloc[((j.time - T0[i]).dt.total_seconds() / 3600 - L).abs().argmin()]), 1) for L in (6, 12, 24, 48, 72)})
    h = hourly(j, T0[i])
    print("     peaks:", [(str(T0[i] + pd.Timedelta(hours=int(k)))[:16], round(k / 24, 1), round(h[k], 1)) for k in h.index[48:-24] if h[k] == h.loc[k - 48:k + 48].max()])
    print("     lows:", [(str(T0[i] + pd.Timedelta(hours=int(k)))[:16], round(k / 24, 1), round(h[k], 1)) for k in h.index[48:-24] if h[k] == h.loc[k - 48:k + 48].min()])
    print("     after max: min %.1f max %.1f; D1 range after day 18 %.1f-%.1f; end %.1f" % (h.loc[h.idxmax():].min(), h.max(), h.loc[18 * 24:].min(), h.loc[18 * 24:].max(), h.iloc[-1]))

print("== 4. INTER-DRIFTER")
t = pd.date_range(max(T0.values()), min(OBS[OBS.ID == i].time.iloc[-1] for i in (1, 2)), freq="1h")
def at(df, t, c):
    return np.interp(t.astype("int64"), df.time.astype("datetime64[ns]").astype("int64"), df[c])
o = {i: OBS[OBS.ID == i] for i in (1, 2)}
so = hav(at(o[1], t, "lat"), at(o[1], t, "lon"), at(o[2], t, "lat"), at(o[2], t, "lon"))
sm = hav(at(base[1], t, "lat"), at(base[1], t, "lon"), at(base[2], t, "lat"), at(base[2], t, "lon"))
print("  obs %.1f-%.1f model %.1f-%.1f, model in 20-40: %.0f%%" % (so.min(), so.max(), sm.min(), sm.max(), 100 * ((sm >= 20) & (sm <= 40)).mean()))

print("== 5. RATES")
for i in (1, 2):
    h = hourly(be[i], T0[i])
    r = ((h.shift(-24) - h) / 86.4).dropna()
    tt = T0[i] + pd.to_timedelta(r.index, unit="h")
    k = r.idxmax()
    pos = o[i].iloc[(o[i].time - (T0[i] + pd.Timedelta(hours=int(k)))).abs().argmin()]
    print("  D%d peak %.3f m/s at %s (%.2fN %.2fE) min %.2f" % (i, r.max(), T0[i] + pd.Timedelta(hours=int(k)), pos.lat, pos.lon, r.min()))
    for s in (["2025-08-14 16:40:17", "2025-08-14 17:00:19", "2025-08-14 18:10:18"] if i == 1 else ["2025-08-06 10:30:15", "2025-08-06 19:30:17", "2025-08-06 21:30:16", "2025-08-08 10:00:15"]):
        q = r.iloc[np.abs(tt - pd.Timestamp(s)).argmin()]
        print("     ", s, "%.3f m/s pct %.0f" % (q, 100 * (r < q).mean()))
    w = W[(.01, 0, i)][1]
    hw = hourly(w, T0[i])
    rw = ((hw.shift(-24) - hw) / 86.4).dropna()
    print("     windage run peak %.3f at %s;" % (rw.max(), T0[i] + pd.Timedelta(hours=int(rw.idxmax()))),
          [(s[8:16], round(float(rw.iloc[np.abs(T0[i] + pd.to_timedelta(rw.index, unit='h') - pd.Timestamp(s)).argmin()]), 3)) for s in (["2025-08-14 16:40", "2025-08-14 18:10"] if i == 1 else ["2025-08-06 10:30", "2025-08-06 19:30", "2025-08-06 21:30", "2025-08-08 10:00"])])
    j = be[i]
    ri = (j.sep.diff() / (j.time.diff().dt.total_seconds() / 3600))[j.time < "2025-08-14 20:00"].dropna()
    print("     instantaneous 1-99%% %.1f..%.1f extremes %.1f %.1f" % (ri.quantile(.01), ri.quantile(.99), ri.min(), ri.max()))
    lon = np.interp(h.index, (o[i].time - T0[i]).dt.total_seconds() / 3600, o[i].lon)
    lon = pd.Series(lon, index=h.index)[r.index]
    print("     |rate| west of 2.5E %.3f east %.3f" % (r[lon < 2.5].abs().mean(), r[lon >= 2.5].abs().mean()))

print("== 6. SPEED AND HEADING")
for i in (1, 2):
    th = pd.date_range(T0[i], o[i].time.iloc[-1], freq="1h")
    def uv(df):
        la, lo = at(df, th, "lat"), at(df, th, "lon")
        return np.diff(lo) * 111320 * np.cos(np.radians(la[1:])) / 3600, np.diff(la) * 111132 / 3600
    (uo, vo), (um, vm) = uv(o[i]), uv(base[i])
    s1, s2 = np.hypot(uo, vo), np.hypot(um, vm)
    dd = np.abs((np.degrees(np.arctan2(vo, uo) - np.arctan2(vm, um)) + 180) % 360 - 180)
    dm = pd.Series(s1 - s2).rolling(24).mean()
    print("  D%d speeds %.2f %.2f frac>0 %.0f%% heading diff median %.0f; daily-mean diff %.2f..%.2f" % (i, s1.mean(), s2.mean(), 100 * (s1 > s2).mean(), np.median(dd), dm.min(), dm.max()))

print("== 7. EVENT WINDOWS: drifter vs CMEMS at drifter; wind")
for i in (1, 2):
    th = pd.date_range((RS[i] - pd.Timedelta("24h")).ceil("h"), (RS[i] + pd.Timedelta("24h")).floor("h"), freq="1h")
    la, lo = at(o[i], th, "lat"), at(o[i], th, "lon")
    u, v = np.gradient(lo) * 111320 * np.cos(np.radians(la)) / 3600, np.gradient(la) * 111132 / 3600
    cm = np.array([sample(CM, sec(q), x, y) for q, x, y in zip(th, lo, la)])
    er = np.array([sample(ER, sec(q), x, y) for q, x, y in zip(th, lo, la)])
    so_, sm_ = np.hypot(u, v), np.hypot(*cm.T)
    dd = np.abs((np.degrees(np.arctan2(v, u) - np.arctan2(cm[:, 1], cm[:, 0])) + 180) % 360 - 180)
    ws = np.hypot(*er.T)
    fr = (np.degrees(np.arctan2(-er[:, 0], -er[:, 1])) + 360) % 360
    an = np.abs((np.degrees(np.arctan2(v, u) - np.arctan2(er[:, 1], er[:, 0])) + 180) % 360 - 180)
    print("  D%d obs speed %.2f (%.2f-%.2f) model %.2f (%.2f-%.2f); heading diff median %.0f IQR %.0f-%.0f" % (i, so_.mean(), so_.min(), so_.max(), sm_.mean(), sm_.min(), sm_.max(), np.median(dd), *np.percentile(dd, (25, 75))))
    print("     wind %.1f-%.1f m/s from %.0f-%.0f, max hourly change %.2f; angle median %.0f IQR %.0f-%.0f" % (ws.min(), ws.max(), fr.min(), fr.max(), np.abs(np.diff(ws)).max(), np.median(an), *np.percentile(an, (25, 75))))
    ii = range(0, len(th), 3)
    for q in ii:
        print("       %s (%.2fN %.2fE) drifter u,v %+.2f %+.2f | model %+.2f %+.2f" % (str(th[q])[5:16], la[q], lo[q], u[q], v[q], *cm[q]))
print("  shear profile at 14 Aug 17:00, u averaged 2.5-3.0E by lat, and at 2.755E")
s = sec("2025-08-14 17:00:19")
for y in np.arange(5.5, 6.31, .05):
    print("     %.2f  %+.2f  %+.2f" % (y, np.nanmean([sample(CM, s, x, y)[0] for x in np.arange(2.5, 3.01, .05)]), sample(CM, s, 2.7551, y)[0]))
q = [sample(CM, sec(RS[2]), .5441 + a, 5.5313 + b) for a in np.linspace(-.1, .1, 9) for b in np.linspace(-.1, .1, 9)]
print("  D2 +-0.1deg: u %.2f-%.2f speed %.2f-%.2f" % (min(x[0] for x in q), max(x[0] for x in q), min(np.hypot(*x) for x in q), max(np.hypot(*x) for x in q)))

print("== 8. DEPTH CLUSTERS")
for i in (1, 2):
    for nm, j in (("currents", be[i]), ("windage", W[(.01, 0, i)][1])):
        h = hourly(j, T0[i])
        r = (h.shift(-24) - h) / 24
        tt = T0[i] + pd.to_timedelta(h.index, unit="h")
        z = depth(np.interp(tt.astype("int64"), o[i].time.astype("datetime64[ns]").astype("int64"), o[i].lat), np.interp(tt.astype("int64"), o[i].time.astype("datetime64[ns]").astype("int64"), o[i].lon))
        d = pd.DataFrame(dict(t=tt, r=r.values, z=z))
        c = d[(np.abs(d.t - RS[i]) <= pd.Timedelta("24h")) & (d.r > .3)]
        print("  D%d %s n %d depth %.0f-%.0f rate %.2f-%.2f first %s z %.0f r %.2f; last %s z %.0f r %.2f" % (i, nm, len(c), c.z.min(), c.z.max(), c.r.min(), c.r.max(), c.t.iloc[0], c.z.iloc[0], c.r.iloc[0], c.t.iloc[-1], c.z.iloc[-1], c.r.iloc[-1]))
    sh = d[(d.z < 50)]
    h = hourly(be[i], T0[i]); r = (h.shift(-24) - h) / 24
    z2 = depth(np.interp(h.index, (o[i].time - T0[i]).dt.total_seconds() / 3600, o[i].lat), np.interp(h.index, (o[i].time - T0[i]).dt.total_seconds() / 3600, o[i].lon))
    f = (z2 < 50) & r.notna().values
    print("     currents: hours in <50 m %d, mean rate %.2f, share >0.3 km/h %.0f%%; <200 m share >0.3: %.0f%%" % (f.sum(), r[f].mean() if f.any() else np.nan, 100 * (r[f] > .3).mean() if f.any() else np.nan, 100 * (r[(z2 < 200) & r.notna().values] > .3).mean()))

print("== 9. FRONT AND SHELF")
F = pd.read_csv("niger_delta_tests/niger_delta_front_particles.csv", parse_dates=["time"])
for p, g in F.groupby("particle"):
    g = g.dropna(subset=["lat"]); k = g.lat.idxmin()
    print("  ", p, "start (%.1f,%.1f) min %.2f at %s end %s (%.2f,%.2f)" % (g.lon.iloc[0], g.lat.iloc[0], g.lat.min(), g.loc[k, "time"], g.time.iloc[-1], g.lon.iloc[-1], g.lat.iloc[-1]))
S = pd.read_csv("niger_delta_tests/shelf_random_walk_particles.csv", parse_dates=["time"])
for p, g in S.groupby("particle"):
    st = hav(g.lat.values[:-1], g.lon.values[:-1], g.lat.values[1:], g.lon.values[1:])
    net = hav(g.lat.iloc[0], g.lon.iloc[0], g.lat.iloc[-1], g.lon.iloc[-1])
    print("   shelf", p, "lon rng %.2f lat rng %.2f net %.1f path %.0f SI %.2f speed %.2f" % (np.ptp(g.lon), np.ptp(g.lat), net, st.sum(), net / st.sum(), st.mean() / 3.6))
g = o[2][(o[2].time >= "2025-08-26") & o[2].lon.between(4.3, 4.8)]
th = pd.date_range("2025-08-26", o[2].time.iloc[-1], freq="2h")
sp = hav(at(o[2], th[:-1], "lat"), at(o[2], th[:-1], "lon"), at(o[2], th[1:], "lat"), at(o[2], th[1:], "lon")) / 7.2
print("   D2 observed 2-hourly speed 26 Aug on: %.2f-%.2f mean %.2f; lon %.2f-%.2f lat %.2f-%.2f" % (sp.min(), sp.max(), sp.mean(), g.lon.min(), g.lon.max(), g.lat.min(), g.lat.max()))
q = o[2][(o[2].time >= "2025-08-26") & (o[2].time <= "2025-09-09")]
st = hav(q.lat.values[:-1], q.lon.values[:-1], q.lat.values[1:], q.lon.values[1:])
net = hav(q.lat.iloc[0], q.lon.iloc[0], q.lat.iloc[-1], q.lon.iloc[-1])
print("   D2 observed same 14 d: net %.0f path %.0f SI %.2f mean speed %.2f lon rng %.2f lat rng %.2f" % (net, st.sum(), net / st.sum(), st.sum() / (14 * 86.4), np.ptp(q.lon), np.ptp(q.lat)))
w = o[2][o[2].time >= "2025-08-26"]
print("   D2 speed_ms column 26 Aug on, 4.3-4.8E: %.2f-%.2f" % (g.speed_ms.min(), g.speed_ms.max()))

print("== 10. VELOCITY DIFFERENCE AT DRIFTER, 24 h after restart; overall rates in shallow water")
for i in (1, 2):
    th = pd.date_range(RS[i].ceil("h"), periods=25, freq="1h")
    la, lo = at(o[i], th, "lat"), at(o[i], th, "lon")
    u, v = np.gradient(lo) * 111320 * np.cos(np.radians(la)) / 3600, np.gradient(la) * 111132 / 3600
    cm = np.array([sample(CM, sec(q), x, y) for q, x, y in zip(th, lo, la)])
    print("  D%d mean |dV| %.2f m/s, mean vector diff (%.2f, %.2f), model u range %.2f..%.2f, drifter u %.2f..%.2f v %.2f..%.2f" % (
        i, np.hypot(u - cm[:, 0], v - cm[:, 1]).mean(), (u - cm[:, 0]).mean(), (v - cm[:, 1]).mean(), cm[:, 0].min(), cm[:, 0].max(), u.min(), u.max(), v.min(), v.max()))
    th = pd.date_range((RS[i] - pd.Timedelta("24h")).ceil("h"), (RS[i] + pd.Timedelta("24h")).floor("h"), freq="1h")
    cm = np.array([sample(CM, sec(q), x, y)[0] for q, x, y in zip(th, at(o[i], th, "lon"), at(o[i], th, "lat"))])
    print("     +-24 h model u at drifter: %.2f..%.2f" % (cm.min(), cm.max()))
    h = hourly(be[i], T0[i]); r = ((h.shift(-24) - h) / 24)
    z = depth(np.interp(h.index, (o[i].time - T0[i]).dt.total_seconds() / 3600, o[i].lat), np.interp(h.index, (o[i].time - T0[i]).dt.total_seconds() / 3600, o[i].lon))
    k = r.notna().values
    for nm, f in (("all", k), ("<50", k & (z < 50)), ("<200", k & (z < 200)), (">=200", k & (z >= 200))):
        if f.any(): print("     depth %s: %d h, >0.3 km/h %.0f%%" % (nm, f.sum(), 100 * (r[f] > .3).mean()))
e = pd.read_csv("euler_outputs/separation_euler.csv", parse_dates=["time"])
for i in (1, 2):
    q = e[e.ID == i].rename(columns={"sep_km": "sep"}).reset_index(drop=True)
    print("  Euler D%d hourly mean %.2f vs RK4 %.2f" % (i, hourly(q, T0[i]).mean(), hourly(be[i], T0[i]).mean()))
