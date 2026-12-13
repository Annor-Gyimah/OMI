"""Tests of Eric's new paragraph (after Section 3.7): east of 2E the current varies on smaller
scales, the model produces similar variability, but puts it in the wrong place.

A. Observed drifter velocity vs CMEMS current at the drifter's own position, west vs east of 2E.
B. Spatial scale of the CMEMS surface current field (speed / velocity-gradient), west vs east.
C. Model particle pairs released 0.1 deg apart: separation after 1, 3, 5 days, west vs east.
D. Straightness of observed drifter and model particle paths over 2-day windows, west vs east.
"""
import sys
sys.stdout.reconfigure(encoding="utf-8")
from core import *  # noqa  (CM, OBS, sample, run, hav, sec)

SPLIT = 2.0
T0, T1 = pd.Timestamp("2025-08-02 18:00"), pd.Timestamp("2025-09-15 08:00")
KM_LON = lambda lat: 111.32 * np.cos(np.radians(lat))

# ---------------- A. velocity at the drifter positions ----------------
def hourly_track(g):
    g = g.sort_values("time")
    t = g.time.astype("datetime64[ns]").astype("int64").values / 1e9
    hrs = np.arange(np.ceil(t[0] / 3600) * 3600, t[-1], 3600.0)
    return hrs, np.interp(hrs, t, g.lon.values), np.interp(hrs, t, g.lat.values)

print("A. Drifter velocity vs CMEMS current at the drifter position (hourly; and 1-day means)")
rowsA = []
for drid in (1, 2):
    s, lo, la = hourly_track(OBS[OBS.ID == drid])
    sm, lom, lam = (s[1:] + s[:-1]) / 2, (lo[1:] + lo[:-1]) / 2, (la[1:] + la[:-1]) / 2
    uo = np.diff(lo) * KM_LON(lam) * 1000 / 3600
    vo = np.diff(la) * 111.132 * 1000 / 3600
    um = np.array([sample(CM, a, b, c) for a, b, c in zip(sm, lom, lam)])
    rowsA.append(pd.DataFrame(dict(ID=drid, s=sm, lon=lom, lat=lam, uo=uo, vo=vo, um=um[:, 0], vm=um[:, 1])))
A = pd.concat(rowsA).dropna()
A["E"] = A.lon > SPLIT


def stats(d):
    wo, wm = d.uo + 1j * d.vo, d.um + 1j * d.vm
    a, b = wo - wo.mean(), wm - wm.mean()
    rho = abs((np.conj(a) * b).mean()) / np.sqrt((abs(a) ** 2).mean() * (abs(b) ** 2).mean())
    return dict(n=len(d), spd_obs=abs(wo).mean(), spd_mod=abs(wm).mean(),
                std_obs=np.sqrt((abs(a) ** 2).mean()), std_mod=np.sqrt((abs(b) ** 2).mean()),
                rms_diff=np.sqrt((abs(wo - wm) ** 2).mean()), vec_corr=rho)


for label, d in (("hourly", A), ("1-day mean", None)):
    if d is None:  # 24-h block means per drifter
        A["day"] = (A.s // 86400).astype(int)
        d = A.groupby(["ID", "day"]).agg(uo=("uo", "mean"), vo=("vo", "mean"), um=("um", "mean"),
                                         vm=("vm", "mean"), lon=("lon", "mean")).reset_index()
        d["E"] = d.lon > SPLIT
    for drid in (1, 2, "both"):
        for side in (False, True):
            q = d[(d.E == side) & ((d.ID == drid) if drid != "both" else True)]
            if len(q) < 3:
                continue
            r = stats(q)
            print(f"  {label:10s} D{drid!s:4s} {'east' if side else 'west'}: n={r['n']:4d}  speed obs/mod "
                  f"{r['spd_obs']:.2f}/{r['spd_mod']:.2f}  variability(std) obs/mod {r['std_obs']:.2f}/{r['std_mod']:.2f} m/s  "
                  f"rms diff {r['rms_diff']:.2f} m/s  vector corr {r['vec_corr']:.2f}")

# ---------------- B. spatial scale of the CMEMS field ----------------
print("\nB. CMEMS current-field length scale L = rms speed / rms velocity gradient (ocean points 5.0N-coast)")
t, y, x, (U, V) = CM
it = np.where((t >= sec(T0)) & (t <= sec(T1)))[0][::6]
jy = (y >= 5.0) & (y <= 6.5)
for name, (x0, x1) in (("west 0-2E", (0.0, 2.0)), ("east 2-5E", (2.0, 5.0))):
    ix = (x >= x0) & (x <= x1)
    u, v = U[np.ix_(it, jy, ix)], V[np.ix_(it, jy, ix)]
    yy = y[jy]
    dx = np.gradient(x[ix]) * KM_LON(yy)[:, None] * 1000
    dy = np.gradient(yy)[:, None] * 111132.0
    g2 = 0
    for f in (u, v):
        fy, fx = np.gradient(f, axis=1), np.gradient(f, axis=2)
        g2 = g2 + (fx / dx) ** 2 + (fy / dy) ** 2
    spd2 = u ** 2 + v ** 2
    ok = np.isfinite(g2) & np.isfinite(spd2)
    L = np.sqrt(spd2[ok].mean() / g2[ok].mean()) / 1000
    zeta = (np.gradient(v, axis=2) / dx - np.gradient(u, axis=1) / dy)
    f0 = 2 * 7.2921e-5 * np.sin(np.radians(yy))[:, None]
    ro = np.nanmean(np.abs(zeta / f0))
    print(f"  {name}: L = {L:.0f} km, mean |vorticity|/f = {ro:.2f}, rms speed = {np.sqrt(spd2[ok].mean()):.2f} m/s")

# ---------------- C. pair separation of model particles ----------------
print("\nC. Model particle pairs released 0.1 deg (about 11 km) apart, CMEMS currents only")
dates = pd.date_range("2025-08-03", "2025-08-31", freq="4D")
lats = [5.6, 5.8, 6.0]
res = []
for name, lons in (("west", [0.6, 1.0, 1.4]), ("east", [2.4, 2.8, 3.2])):
    for t0 in dates:
        for lo in lons:
            for la in lats:
                if not np.isfinite(sample(CM, sec(t0), lo, la)[0]) or not np.isfinite(sample(CM, sec(t0), lo + 0.1, la)[0]):
                    continue
                a = run(t0, lo, la, t0 + pd.Timedelta(days=5))
                b = run(t0, lo + 0.1, la, t0 + pd.Timedelta(days=5))
                n = min(len(a), len(b))
                sp = hav(a.lat.values[:n], a.lon.values[:n], b.lat.values[:n], b.lon.values[:n])
                rec = dict(region=name, t0=t0, lon=lo, lat=la, d0=sp[0])
                for dd in (1, 3, 5):
                    rec[f"d{dd}"] = sp[24 * dd] if n > 24 * dd else np.nan
                res.append(rec)
C = pd.DataFrame(res)
for name, g in C.groupby("region"):
    print(f"  {name}: pairs={len(g)}, initial {g.d0.mean():.1f} km; median separation after 1 d "
          f"{g.d1.median():.0f} km, 3 d {g.d3.median():.0f} km, 5 d {g.d5.median():.0f} km; "
          f"fraction >50 km at 5 d {np.mean(g.d5.dropna() > 50):.0%} (n at 5 d = {g.d5.notna().sum()})")

# ---------------- D. straightness over 2-day windows ----------------
print("\nD. Straightness (net / path length) over 2-day windows; low = loopier, smaller-scale motion")
def straight(lo, la, win=48):
    out = []
    for k in range(0, len(lo) - win, 12):
        seg_lo, seg_la = lo[k:k + win + 1], la[k:k + win + 1]
        path = hav(seg_la[:-1], seg_lo[:-1], seg_la[1:], seg_lo[1:]).sum()
        net = hav(seg_la[0], seg_lo[0], seg_la[-1], seg_lo[-1])
        out.append((seg_lo.mean(), net / path if path > 0 else np.nan))
    return out

obsS = []
for drid in (1, 2):
    s, lo, la = hourly_track(OBS[OBS.ID == drid])
    obsS += straight(lo, la)
obsS = pd.DataFrame(obsS, columns=["lon", "S"])
front = pd.read_csv("niger_delta_tests/niger_delta_front_particles.csv", parse_dates=["time"])
modS = []
pid = [c for c in front.columns if c not in ("time", "lon", "lat")][0]
for _, g in front.groupby(pid):
    modS += straight(g.lon.values, g.lat.values)
modS = pd.DataFrame(modS, columns=["lon", "S"])
for name, d in (("observed drifters", obsS), ("model particles (Fig 7 set)", modS)):
    w, e = d[d.lon <= SPLIT].S, d[d.lon > SPLIT].S
    print(f"  {name}: west median {w.median():.2f} (n={len(w)}), east median {e.median():.2f} (n={len(e)})")

C.to_csv("niger_delta_tests/pair_separation_west_east.csv", index=False)
