import sys
sys.path.insert(0, r"C:\Users\Annorion\Desktop\ANALYSIS\OMI\figure_scripts")
from core import *
import pickle
K = pickle.load(open("restart_currents_only/reanalysis_runs.pkl", "rb"))
for i in (1, 2):
    m = K["base"][i]; o = OBS[OBS.ID == i]
    k = m.lat.idxmin(); print("D%d model min lat %.2f at %.2fE %s; max lat %.2f; end %.2fE %.2fN" % (i, m.lat[k], m.lon[k], m.time[k], m.lat.max(), m.lon.iloc[-1], m.lat.iloc[-1]))
    for x in (1.0, 1.5, 2.0, 2.25, 2.5, 2.75, 3, 3.5, 4):
        a = m[m.lon >= x].iloc[0]; b = o[o.lon >= x].iloc[0]
        print("   first at %.2fE: model %s %.2fN | drifter %s %.2fN" % (x, str(a.time)[5:16], a.lat, str(b.time)[5:16], b.lat))
    k = o.lat.idxmin(); print("   obs min lat", o.lat[k], o.lon[k], o.time[k])
