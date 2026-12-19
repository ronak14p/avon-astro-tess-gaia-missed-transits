"""Rebuild the survey from the public archive cache, optionally retrieving missing files."""

import os

for k in (
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "OMP_NUM_THREADS",
):
    os.environ[k] = "1"
from pathlib import Path

os.environ["MPLCONFIGDIR"] = str(Path(".venv/mpl").resolve())
os.environ["XDG_CONFIG_HOME"] = str(Path(".venv/config").resolve())
Path(".venv/config").mkdir(exist_ok=True, parents=True)
import argparse
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

import archive as ar
import search as se
import select_stars as ss
import trials

CONTROL = 278683844
REJECT = 349275562


def labels(stars):
    toi = pd.read_csv(ar.RAW / "toi.csv", dtype={"toi": str})
    ctoi = pd.read_csv(ar.ctoi(), dtype={"CTOI": str})
    cols = ["tic", "kind", "label", "disposition", "period_d", "epoch_bjd"]
    t = toi[["tid", "toi", "tfopwg_disp", "pl_orbper", "pl_tranmid"]].copy()
    c = ctoi[
        ["TIC ID", "CTOI", "User Disposition", "Period (days)", "Transit Epoch (BJD)"]
    ].copy()
    t.insert(1, "kind", "TOI")
    c.insert(1, "kind", "CTOI")
    t.columns = c.columns = cols
    cat = pd.concat([t, c], ignore_index=True)
    cat = cat[cat.tic.isin(stars.index)].copy()
    cat["in_band"] = cat.period_d.between(0.65, 15)
    cat["selected"] = cat.tic.map(stars.selected)
    return cat


def associate(peaks, cat):
    tagged = []
    for _, r in peaks.iterrows():
        entry = cat[cat.tic == r.tic].copy()
        msg = dict(
            catalog_ids="|".join(entry.label),
            catalog_match="",
            epoch_offset_h=np.nan,
            period_match=False,
            ephemeris_match=False,
        )
        if len(entry) and r.first_fail != "threshold":
            e = entry.loc[abs(r.period / entry.period_d - 1).idxmin()]
            offset = 24 * se.phase(r.t0 + 2457000, e.period_d, e.epoch_bjd)
            ok = abs(r.period / e.period_d - 1) < 0.002
            msg.update(
                catalog_match=e.label if ok else "",
                epoch_offset_h=offset if ok else np.nan,
                period_match=ok,
                ephemeris_match=ok and abs(offset) <= r.duration_h / 2,
            )
        tagged.append(msg)
    return pd.concat([peaks, pd.DataFrame(tagged)], axis=1)


def funnel(a):
    out = []
    for name, part in [
        ("blind", a[a.population == "blind"]),
        ("comparison", a[a.population != "blind"]),
    ]:
        for step in (1, 2, 0):
            sub = part if not step else part[part.iteration == step]
            for cut in [
                "input",
                "threshold",
                "repeat",
                "phase_noise",
                "shape",
                "parity",
                "secondary",
                "centroid",
                "sap",
                "blend",
            ]:
                sub = sub[sub.first_fail != cut]
                out.append(
                    dict(
                        group=name,
                        iteration=step,
                        after=cut,
                        peaks=len(sub),
                        stars=sub.tic.nunique(),
                    )
                )
    return pd.DataFrame(out)


def fixed(lc, r):
    t, y = lc[:2]
    p, d = r.period, r.duration_h / 24
    phi = se.phase(t, p, r.t0)
    ref = np.median(y[np.abs(phi) > d])

    def value(x):
        pick = np.abs(se.phase(phi, p, x)) < d / 2
        return ref - y[pick].mean() if pick.any() else np.nan

    controls = [value(x) for x in np.linspace(1.15 * d, p - 1.15 * d, 101)]
    k = (abs(phi) < d / 2).sum()
    return dict(
        depth=value(0),
        n_in=k,
        noise=max(
            se.mad(np.array(controls)[np.isfinite(controls)]), se.mad(y) / np.sqrt(k)
        ),
    )


def follow(stars, a):
    out = []
    for s in range(3, 7):
        urls = ar.products(s)
        for i in (CONTROL, REJECT):
            if not (ar.RAW / f"lc/{i}_{s}.npz").exists():
                ar.acquire((i, s, urls[i]))
    for i in (CONTROL, REJECT):
        h = stars.loc[i]
        layers = {s: se.sector(h, s)[0] for s in range(1, 7)}
        layers[0] = np.hstack([layers[s] for s in range(3, 7)])
        for _, r in a[a.tic == i].iterrows():
            for s, lc in layers.items():
                out.append(
                    dict(
                        tic=i,
                        iteration=r.iteration,
                        sector=s,
                        period=r.period,
                        **fixed(lc, r),
                    )
                )
    return pd.DataFrame(out)


def run(dest, offline, workers=6):
    ar.offline = offline
    for d in ("figures", "tables", "paper"):
        (dest / d).mkdir(exist_ok=True, parents=True)
    stars, near, cuts = ss.select()
    if not offline:
        ss.download(stars)
    selected = stars[stars.selected]
    blind = selected[selected.population == "blind"]
    cat = labels(stars)
    with ProcessPoolExecutor(workers) as pool:
        raw = pd.DataFrame(
            sum(pool.map(se.analyze, [h for _, h in selected.iterrows()]), [])
        )
        a = associate(raw.join(selected, on="tic"), cat)
        candidates = a[(a.population == "blind") & (a["flags"] == "pass")]
        print(
            f"Peaks {len(a)}, above threshold {(a.first_fail != 'threshold').sum()}, blind survivors {len(candidates)}",
            flush=True,
        )
        assert candidates.empty, "Reassess zero-count limits before publication"
        inj = pd.DataFrame(pool.map(trials.recover, trials.trials(blind), chunksize=3))
    eff = trials.summary(inj, len(blind))
    followup = follow(stars, a)
    mod = pd.DataFrame(
        [
            se.modulation(i, k)
            for i in a.loc[a.first_fail != "threshold", "tic"].unique()
            for k in range(1, 7 if i in [REJECT, CONTROL] else 3)
        ]
    )
    tables = dict(
        modulation=mod,
        sample=stars.rename_axis("tic").reset_index(),
        neighbors=near,
        selection=pd.DataFrame(cuts.items(), columns=["stage", "stars"]),
        catalog=cat,
        vetting=a,
        signals=a[a.first_fail != "threshold"],
        candidates=candidates,
        funnel=funnel(a),
        synthetic_injections=inj,
        recovery=eff,
        followup=followup,
    )
    for name, df in tables.items():
        df.to_csv(dest / "tables" / f"{name}.csv", index=False, float_format="%.12g")
    import graphics
    import manuscript

    graphics.draw(dest / "figures", tables)
    manuscript.write(dest / "paper", tables)
    print(
        f"Rebuilt {len(tables)} tables and {len(inj)} synthetic trials on {inj.tic.nunique()} stars",
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--workers", type=int, default=6, choices=range(1, 8))
    args = parser.parse_args()
    run(Path("."), args.offline, args.workers)
