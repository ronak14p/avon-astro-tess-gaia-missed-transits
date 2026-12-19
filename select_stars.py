import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

import archive as ar


def xyz(a, b):
    u, v = np.deg2rad([a, b])
    return np.array([np.cos(u) * np.cos(v), np.sin(u) * np.cos(v), np.sin(v)]).T


def preliminary():
    ar.catalogs()
    data = ar.tic_table()
    ps = pd.read_csv(ar.RAW / "confirmed.csv").dropna(subset=["ra", "dec"])
    dist = cKDTree(xyz(ps.ra, ps.dec)).query(xyz(data.ra, data.dec))[0] * 206264.806
    data["ps_arcsec"] = dist
    data["ps"] = data.index.isin(pd.to_numeric(ps.tic_id.str[4:])) | (dist < 10)
    data["toi"] = data.index.isin(pd.read_csv(ar.RAW / "toi.csv").tid)
    data["ctoi"] = data.index.isin(pd.read_csv(ar.ctoi(), encoding="latin1")["TIC ID"])
    cuts = {
        "paired": len(ar.products(1).keys() & ar.products(2).keys()),
        "TIC": len(data),
    }
    df = data
    for key, ok in [
        ("bright", (data.Tmag >= 7) & (data.Tmag < 11)),
        (
            "dwarf",
            (data.rad > 0) & (data.rad < 1.45) & (data.logg > 4.1) & (data.mass > 0),
        ),
        (
            "clean",
            (data.contratio >= 0)
            & (data.contratio < 0.10)
            & data.pmRA.notna()
            & data.pmDEC.notna()
            & data.disposition.isna(),
        ),
        ("no_ps", ~data.ps),
    ]:
        df = df[ok.loc[df.index]]
        cuts[key] = len(df)
    df = pd.concat(
        [df[df.toi | df.ctoi], df[~(df.toi | df.ctoi)].sample(360, random_state=1907)]
    )
    cuts["draw"] = len(df)
    print(cuts, df.toi.sum(), df.ctoi.sum(), flush=True)
    return df, cuts


def download(df):
    from concurrent.futures import ThreadPoolExecutor, as_completed

    prods = {s: ar.products(s) for s in (1, 2)}
    jobs = [(int(i), s, prods[s][i]) for i in df.index for s in prods]
    missing = [j for j in jobs if not (ar.RAW / f"lc/{j[0]}_{j[1]}.npz").exists()]
    if not missing:
        return
    assert not ar.offline
    failed = []
    with ThreadPoolExecutor(4) as pool:
        tasks = {pool.submit(ar.acquire, j): j for j in missing}
        for n, f in enumerate(as_completed(tasks)):
            try:
                f.result()
            except Exception as e:
                print(tasks[f], e, flush=True)
                failed.append(tasks[f])
            if n % 40 == 0:
                print(n + 1, "of", len(missing), flush=True)
    if failed:
        raise RuntimeError(failed)


def match(df, sky):
    tree = cKDTree(xyz(sky.ra, sky.dec))
    a = df.ra + df.pmRA * 16 / (3.6e6 * np.cos(np.deg2rad(df.dec)))
    b = df.dec + df.pmDEC * 16 / 3.6e6
    sep, ix = tree.query(xyz(a, b), k=2)
    hosts = sky.iloc[ix[:, 0]].copy()
    hosts.index = df.index
    hosts["offset"] = sep[:, 0] * 206264.806
    hosts["next"] = sep[:, 1] * 206264.806
    fields = []
    for i, h in hosts.iterrows():
        v = xyz(h.ra, h.dec)
        sub = sky.iloc[tree.query_ball_point(v, 60 / 206264.806)].copy()
        sub["tic"] = i
        sub["east"] = (
            ((sub.ra - h.ra + 180) % 360 - 180) * np.cos(np.deg2rad(h.dec)) * 3600
        )
        sub["north"] = (sub.dec - h.dec) * 3600
        sub["arcsec"] = np.linalg.norm(xyz(sub.ra, sub.dec) - v, axis=1) * 206264.806
        sub["ratio"] = 10 ** (-0.4 * (sub.phot_g_mean_mag - h.phot_g_mean_mag))
        fields.append(sub[sub.source_id != h.source_id])
    near = pd.concat(fields).sort_values(["tic", "arcsec"])
    hosts["maxratio"] = near.groupby("tic").ratio.max().reindex(hosts.index).fillna(0)
    hosts["n60"] = near.groupby("tic").size().reindex(hosts.index).fillna(0).astype(int)
    hosts["unknown_g"] = (
        near.ratio.isna()
        .groupby(near.tic)
        .sum()
        .reindex(hosts.index)
        .fillna(0)
        .astype(int)
    )
    hosts["sumratio"] = near.groupby("tic").ratio.sum().reindex(hosts.index).fillna(0)
    return df[
        [
            "Tmag",
            "mass",
            "rad",
            "logg",
            "Teff",
            "contratio",
            "GAIAmag",
            "ps_arcsec",
            "toi",
            "ctoi",
        ]
    ].join(hosts), near


def select():
    import cones

    df, cuts = preliminary()
    sky = cones.field(df)
    stars, near = match(df, sky)
    stars["gaia_eb"] = stars.source_id.isin(cones.gaia_eb(stars).source_id)
    classes = cones.variables(stars).set_index("source_id")
    stars = stars.join(classes, on="source_id")
    stars["exofop"] = stars.index.isin(
        pd.read_csv(ar.exofop(), low_memory=False)["TIC ID"]
    )
    stars["simbad"] = "unavailable"
    path = ar.fetch(
        "eb_cds.tsv",
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
        {"-source": "J/ApJS/258/16", "-out.max": "10000"},
        convert=ar.strip_header,
    )
    eb = pd.read_csv(path, sep="\t", comment="#", dtype=str)
    stars["eb"] = stars.index.isin(pd.to_numeric(eb.TIC, errors="coerce").dropna())
    stars["population"] = np.select(
        [stars.toi | stars.exofop, stars.ctoi, stars.eb | stars.gaia_eb],
        ["TOI", "CTOI", "binary"],
        "blind",
    )
    stars["selected"] = True
    for name, mask in [
        (
            "match",
            (stars.offset < 0.8)
            & (stars.next > 1)
            & ((stars.GAIAmag - stars.phot_g_mean_mag).abs() < 0.5),
        ),
        (
            "astrometry",
            (stars.ruwe < 1.4)
            & (stars.non_single_star == 0)
            & (stars.parallax_over_error >= 10)
            & stars.bp_rp.notna(),
        ),
        ("field", (stars.maxratio < 0.10) & (stars.sumratio < 0.20)),
    ]:
        stars["selected"] &= mask
        cuts[name] = int(stars.selected.sum())
    print(cuts, stars[stars.selected].population.value_counts(), flush=True)
    return stars, near, cuts
