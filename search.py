"""Period search. Times in BTJD, flux in ppm, centroids in pixels."""

import numpy as np
from astropy.timeseries import BoxLeastSquares
from scipy.ndimage import median_filter

from archive import RAW

PERIODS = np.geomspace(0.65, 15.0, 8000)
DUR = np.array([1, 1.5, 2, 3, 4, 5]) / 24


def mad(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def phase(t, p, t0):
    return (t - t0 + 0.5 * p) % p - 0.5 * p


def scale(p, h):
    return 4.2083 * p ** (2 / 3) * h.mass ** (1 / 3) / h.rad


def injection(t, h, trial):
    """Synthetic uniform-brightness trapezoid with circular contact times."""
    p, r, epoch, b = trial
    k = r / (109.1 * h.rad)
    a = scale(p, h)

    def contact(z):
        return p / np.pi * np.arcsin(np.sqrt(max(0, z * z - b * b) / (a * a - b * b)))

    t14, t23 = contact(1 + k), contact(1 - k)
    return k * k * np.clip((t14 - 2 * np.abs(phase(t, p, epoch))) / (t14 - t23), 0, 1)


def sector(h, s, trial=None):
    with np.load(RAW / f"lc/{h.name}_{s}.npz") as d:
        assert d["TIC"] == h.name and d["sector"] == s
        t, q, y, f, x, z = (
            d[n].astype(int if n == "QUALITY" else float)
            for n in [
                "TIME",
                "QUALITY",
                "PDCSAP_FLUX",
                "SAP_FLUX",
                "MOM_CENTR1",
                "MOM_CENTR2",
            ]
        )
        crowd = float(d["CROWDSAP"])
    good = (q == 0) & np.isfinite(t + y + f + x + z)
    dumps = t[(q & 32 != 0) & np.isfinite(t)]
    if len(dumps):
        j = np.searchsorted(dumps, t)
        good &= (abs(t - dumps[np.minimum(j, len(dumps) - 1)]) > 0.08) & (
            abs(t - dumps[np.maximum(j - 1, 0)]) > 0.08
        )
    t, y, f, x, z = [v[good] for v in (t, y, f, x, z)]
    if trial is not None:
        drop = injection(t, h, trial)
        y *= 1 - drop
        f *= 1 - crowd * drop
    blocks = []
    for seg in np.split(np.arange(len(t)), np.where(np.diff(t) > 0.20)[0] + 1):
        if len(seg) < 600:
            continue
        idx = ((t[seg] - t[seg[0]]) * 144 + 0.1).astype(int)
        n = np.bincount(idx)
        use = n >= 3
        avg = lambda a: np.bincount(idx, weights=a[seg])[use] / n[use]
        tt = avg(t)

        def flat(a, flux=True):
            yb = avg(a)
            trend = median_filter(yb, 145, mode="reflect")
            return (yb / trend - 1) * 1e6 if flux else yb - trend

        yy = flat(y)
        ok = (tt > tt[0] + 0.15) & (tt < tt[-1] - 0.15) & (yy < 8 * mad(yy))
        blocks.append(
            np.stack([tt, yy, flat(f), flat(x, False), flat(z, False), tt * 0 + s])[
                :, ok
            ]
        )
    return np.hstack(blocks), crowd


def prepare(h, trial=None):
    a, c1 = sector(h, 1, trial)
    b, c2 = sector(h, 2, trial)
    assert min(a.shape[1], b.shape[1]) >= 1500
    return np.hstack([a, b]), min(c1, c2)


def peak(lc):
    t, y = lc[:2]
    sig = mad(y)
    bls = BoxLeastSquares(t, y, dy=np.full_like(y, sig))
    res = bls.power(PERIODS, DUR, oversample=4, objective="snr")
    k = np.argmax(res.power)
    p = PERIODS[k]
    fine = bls.power(
        np.clip(p * np.linspace(0.99955, 1.00045, 41), 0.65, 15),
        DUR,
        oversample=10,
        objective="snr",
    )
    j = np.argmax(fine.power)
    power = res.power
    r = dict(
        period=fine.period[j],
        t0=fine.transit_time[j],
        duration_h=24 * fine.duration[j],
        depth_ppm=fine.depth[j],
        snr=fine.depth_snr[j],
        sde=(power[k] - np.median(power)) / mad(power),
        scatter=sig,
    )
    return r, power


def vet(h, lc, crowd, r):
    t, y, sap, x, z, s = lc
    p, t0, d, dep, sig = [
        r[k] for k in ("period", "t0", "duration_h", "depth_ppm", "scatter")
    ]
    d /= 24
    ph = phase(t, p, t0)
    tr = abs(ph) < d / 2
    cycle = np.rint((t - t0) / p).astype(int)
    base = abs(ph) > d
    ref = np.median(y[base])

    def depth(m):
        return ref - y[m].mean() if m.any() else np.nan

    # Matched duration boxes at off-transit phases, excluding overlap.
    centers = np.linspace(1.15 * d, p - 1.15 * d, 101)
    order = np.argsort(ph % p)
    a, b = np.searchsorted((ph % p)[order], [centers - d / 2, centers + d / 2])

    def null(v):
        cum = np.r_[0, np.cumsum(v[order])]
        return np.median(v[base]) - (cum[b] - cum[a]) / np.maximum(1, b - a)

    noise = max(mad(null(y)), sig / np.sqrt(tr.sum()))
    even = tr & (cycle % 2 == 0)
    odd = tr & ~even
    se = noise * np.sqrt(tr.sum() * (1 / max(1, odd.sum()) + 1 / max(1, even.sum())))
    odds = abs(depth(odd) - depth(even)) / se
    sec = null(y)

    def cent(v):
        return abs(np.median(v[base]) - v[tr].mean()) / max(
            mad(null(v)), mad(v) / np.sqrt(tr.sum()), 1e-10
        )

    distinct, n = np.unique(cycle[tr], return_counts=True)
    use = n >= max(3, 0.5 * d * 144)
    events = [depth(tr & (cycle == k)) for k in distinct[use]]
    ds = [depth(tr & (s == k)) for k in (1, 2)]
    rp = 109.1 * h.rad * np.sqrt(dep * 1e-6)
    td = p / np.pi * np.arcsin(min(1, (1 + np.sqrt(dep * 1e-6)) / scale(p, h)))
    r.update(
        rp_earth=rp,
        duration_ratio=d / td,
        events=len(events),
        positive=sum(v > 0 for v in events),
        odd_ppm=depth(odd),
        even_ppm=depth(even),
        odd_z=odds,
        secondary_z=sec[50] / noise,
        max_secondary_z=sec.max() / noise,
        secondary_phase=centers[np.argmax(sec)] / p,
        centroid_z=max(cent(x), cent(z)),
        red_snr=dep / noise,
        s1_ppm=ds[0],
        s2_ppm=ds[1],
        sap_ppm=np.median(sap[base]) - sap[tr].mean(),
        neighbor_ppm=h.maxratio / (1 + h.maxratio) * 1e6,
        crowd=crowd,
        n_bin=len(t),
    )
    checks = dict(
        threshold=r["snr"] >= 9 and r["sde"] >= 6,
        repeat=len(events) >= 3
        and r["positive"] >= 0.65 * len(events)
        and all(v > 0.2 * dep for v in ds),
        phase_noise=r["red_snr"] >= 7,
        shape=0.25 <= d / td <= 1.55 and rp <= 18 and d / p <= 0.15,
        parity=odds < 3.5,
        secondary=sec[50] < 4 * noise and sec.max() < 5 * noise,
        centroid=r["centroid_z"] < 4,
        sap=r["sap_ppm"] > 0.25 * dep,
        blend=r["neighbor_ppm"] < dep and h.unknown_g == 0,
    )
    r["flags"] = "|".join(k for k, v in checks.items() if not v) or "pass"
    r["first_fail"] = r["flags"].split("|")[0]
    return r


def analyze(h):
    lc, c = prepare(h)
    out = []
    for step in [1, 2]:
        r, power = peak(lc)
        r = vet(h, lc, c, r)
        out.append(dict(tic=h.name, iteration=step, **r))
        if r["first_fail"] == "threshold":
            break
        lc = lc[:, abs(phase(lc[0], r["period"], r["t0"])) > r["duration_h"] / 24 * 0.8]
    return out


def modulation(i, s):
    from astropy.timeseries import LombScargle

    with np.load(RAW / f"lc/{i}_{s}.npz") as d:
        t, y = d["TIME"], d["PDCSAP_FLUX"].astype(float)
        good = (d["QUALITY"] == 0) & np.isfinite(y + t)
        t, y = t[good], y[good]
        y = (y / np.median(y) - 1) * 1e3
    freq = np.linspace(1 / 15, 1 / 0.65, 20000)
    power = LombScargle(t, y).power(freq)
    k = power.argmax()
    return dict(
        tic=i,
        sector=s,
        ls_period=1 / freq[k],
        ls_power=power[k],
        width_ppt=np.percentile(y, 99) - np.percentile(y, 1),
    )
