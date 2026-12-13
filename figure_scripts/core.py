"""Shared RK4 integrator and matching code. Linear interpolation in time, bilinear in space, for currents and winds."""
import os
os.chdir(r"C:\Users\Annorion\Desktop\ANALYSIS\OMI")
import numpy as np, pandas as pd, xarray as xr


def _field(ds, names):
    tn = "valid_time" if "valid_time" in ds.dims else "time"
    xn, yn = "longitude", "latitude"
    for d in ("depth", "number", "expver"):
        if d in ds.dims:
            ds = ds.isel({d: 0})
    ds = ds.sortby(yn).sortby(xn).sortby(tn)
    t = ds[tn].values.astype("datetime64[ns]").astype("int64") / 1e9
    return (t, ds[yn].values.astype(float), ds[xn].values.astype(float),
            [ds[n].transpose(tn, yn, xn).values.astype(float) for n in names])


CM = _field(xr.open_dataset("cmems_mod_glo_phy_anfc_0.083deg_PT1H-m_1790899328999.nc"), ["uo", "vo"])
ER = _field(xr.open_dataset("ERA5_wind_u10_v10.nc"), ["u10", "v10"])
OBS = pd.read_csv("drifter_cleaned_noShip.csv", parse_dates=["time"]).sort_values(["ID", "time"]).reset_index(drop=True)


def sec(t):
    return pd.Timestamp(t).value / 1e9


def sample(F, s, lon, lat):
    t, y, x, A = F
    if not (t[0] <= s <= t[-1] and y[0] <= lat <= y[-1] and x[0] <= lon <= x[-1]):
        return np.nan, np.nan
    k = min(np.searchsorted(t, s, "right") - 1, len(t) - 2)
    j = min(np.searchsorted(y, lat, "right") - 1, len(y) - 2)
    i = min(np.searchsorted(x, lon, "right") - 1, len(x) - 2)
    a = (s - t[k]) / (t[k + 1] - t[k])
    b = (lat - y[j]) / (y[j + 1] - y[j])
    c = (lon - x[i]) / (x[i + 1] - x[i])
    W = np.multiply.outer(np.multiply.outer([1 - a, a], [1 - b, b]), [1 - c, c])
    return tuple(float((W * B[k:k + 2, j:j + 2, i:i + 2]).sum()) for B in A)


def vel(s, lon, lat, alpha, theta):
    u, v = sample(CM, s, lon, lat)
    if alpha:
        w, z = sample(ER, s, lon, lat)
        th = np.radians(theta)
        u += alpha * (w * np.cos(th) + z * np.sin(th))
        v += alpha * (-w * np.sin(th) + z * np.cos(th))
    return u / (111320.0 * np.cos(np.radians(lat))), v / 111132.0


def run(t0, lon, lat, tend, alpha=0.0, theta=0.0, dt=3600.0):
    """Hourly track; stops at the last position from which a full step is defined."""
    s, e = sec(t0), sec(tend)
    out = [(s, lon, lat)]
    while s < e:
        k1 = vel(s, lon, lat, alpha, theta)
        k2 = vel(s + dt / 2, lon + k1[0] * dt / 2, lat + k1[1] * dt / 2, alpha, theta)
        k3 = vel(s + dt / 2, lon + k2[0] * dt / 2, lat + k2[1] * dt / 2, alpha, theta)
        k4 = vel(s + dt, lon + k3[0] * dt, lat + k3[1] * dt, alpha, theta)
        n = lon + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        m = lat + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        if not (np.isfinite(n) and np.isfinite(m)):
            break
        lon, lat = n, m
        s += dt
        out.append((s, lon, lat))
    d = pd.DataFrame(out, columns=["s", "lon", "lat"])
    d["time"] = [pd.Timestamp(int(round(v * 1e3)), unit="ms") for v in d.s]
    return d[["time", "lon", "lat"]]


def hav(a, b, c, d):
    a, b, c, d = map(np.radians, (a, b, c, d))
    return 2 * 6371.0 * np.arcsin(np.sqrt(np.sin((c - a) / 2) ** 2 + np.cos(a) * np.cos(c) * np.sin((d - b) / 2) ** 2))


def match(track, drid, t0=None):
    """Model track interpolated linearly to each GPS fix time."""
    g = OBS[OBS.ID == drid]
    if t0 is not None:
        g = g[g.time >= t0]
    # the last fix may fall a fraction of a second outside the track
    g = g[(g.time >= track.time.iloc[0]) & (g.time <= track.time.iloc[-1])].reset_index(drop=True)
    x = track.time.astype("datetime64[ns]").astype("int64")
    q = g.time.astype("datetime64[ns]").astype("int64")
    j = g[["time", "lat", "lon"]].copy()
    j["lat_m"], j["lon_m"] = np.interp(q, x, track.lat), np.interp(q, x, track.lon)
    j["sep"] = hav(j.lat, j.lon, j.lat_m, j.lon_m)
    return j


def hourly(j, t0, col="sep"):
    """Linear interpolation to whole hours since t0."""
    h = (j.time - pd.Timestamp(t0)).dt.total_seconds().values / 3600
    g = np.arange(0, np.floor(h[-1] + 1e-9) + 1)
    return pd.Series(np.interp(g, h, j[col].values), index=g.astype(int))
