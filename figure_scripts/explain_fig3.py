import sys
sys.path.insert(0, r"C:\Users\Annorion\Desktop\ANALYSIS\OMI\figure_scripts")
from core import *
import pickle
K = pickle.load(open("restart_currents_only/reanalysis_runs.pkl", "rb"))
RS = {1: "2025-08-14 17:00:19", 2: "2025-08-06 19:30:17"}
for i in (1, 2):
    g = OBS[OBS.ID == i]; r0 = g[g.time == pd.Timestamp(RS[i])].iloc[0]
    for a, nm in ((.01, "1% windage (old setup)"), (0, "currents only (new setup)")):
        o = K["be"][i] if a == 0 else K["W"][(a, 0, i)][1]
        o = o[o.time >= r0.time].reset_index(drop=True)
        rm = match(run(r0.time, r0.lon, r0.lat, g.time.iloc[-1], a, 0), i, r0.time)
        O, R = hourly(o, r0.time), hourly(rm, r0.time); n = min(O.index[-1], R.index[-1]); f = min(n, 120)
        print("D%d %s: sep0 %.1f; shared %.2f d; growth at shared end orig %+.1f rest %+.1f; 1-day growth orig %+.1f rest %+.1f; first %.1f d mean sep orig %.1f rest %.1f" % (
            i, nm, O[0], n/24, O[n]-O[0], R[n], O[24]-O[0], R[24], f/24, O.loc[:f].mean(), R.loc[:f].mean()))
        o2, r2 = o.sep, rm.sep
        print("     per-fix, each to its own end: orig mean %.1f max %.1f (n %d, %.1f d) | rest mean %.1f max %.1f (n %d, %.1f d)" % (o2.mean(), o2.max(), len(o2), (o.time.iloc[-1]-r0.time).total_seconds()/86400, r2.mean(), r2.max(), len(r2), (rm.time.iloc[-1]-r0.time).total_seconds()/86400))
