import sys
sys.path.insert(0, r"C:\Users\Annorion\Desktop\ANALYSIS\OMI\figure_scripts")
from core import *
s = xr.open_dataset("cmems_mod_glo_phy_my_0.083deg_P1D-m_so_1.50E-7.00E_2.00N-7.00N_0.49-9.57m_2025-07-26-2026-05-26.nc").so
print("depths", s.depth.values if "depth" in s.dims else None)
s = s.isel(depth=0) if "depth" in s.dims else s
s = s.sel(longitude=slice(2, 7), latitude=slice(3.5, 7)).load()
x = s.sel(time="2025-08-20").squeeze()
lo, la = np.meshgrid(x.longitude, x.latitude)
f = x.values < 31
print("20 Aug min %.1f; <31 PSU cells %d, lon %.2f-%.2f lat %.2f-%.2f" % (np.nanmin(x), f.sum(), lo[f].min(), lo[f].max(), la[f].min(), la[f].max()))
g = OBS[(OBS.ID == 1) & (OBS.time >= "2025-08-20") & (OBS.time < "2025-08-29")].reset_index(drop=True)
def smp(t, a, b):
    return float(s.sel(time=t, method="nearest").interp(latitude=a, longitude=b))
sn = np.array([float(x.interp(latitude=a, longitude=b)) for a, b in zip(g.lat, g.lon)])
sd = np.array([smp(t, a, b) for t, a, b in zip(g.time, g.lat, g.lon)])
print("D1 20-28 Aug: same-day salinity %.2f-%.2f median %.2f; on 20 Aug snapshot %.2f-%.2f; within 0.5 PSU of 34: same-day %.0f%%, snapshot %.0f%%" % (sd.min(), sd.max(), np.median(sd), sn.min(), sn.max(), 100*np.mean(abs(sd-34) < .5), 100*np.mean(abs(sn-34) < .5)))
for q0, q1 in (("2025-08-20", "2025-08-29"), ("2025-08-30", "2025-09-04")):
    h = OBS[(OBS.ID == 1) & (OBS.time >= q0) & (OBS.time < q1)]
    m = pd.Series([smp(t, a, b) for t, a, b in zip(h.time, h.lat, h.lon)], index=h.time).resample("1D").mean()
    print(q0, m.round(2).to_dict().values())
d = [min(hav(a, b, la[(abs(s.sel(time=t, method="nearest").values - 34) < .15)], lo[(abs(s.sel(time=t, method="nearest").values - 34) < .15)])) for t, a, b in zip(g.time[::4], g.lat[::4], g.lon[::4])]
print("distance from D1 to nearest ~34 PSU cell 20-28 Aug: median %.0f km, max %.0f km" % (np.median(d), max(d)))
