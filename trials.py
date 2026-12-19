import numpy as np
import pandas as pd
from scipy.stats import beta

from search import peak, phase, prepare, vet


def trials(blind):
    rng = np.random.default_rng(552211)
    for p in (1.25, 3.6, 9.7):
        for r in (2, 4, 8):
            for j in range(80):
                h = blind.iloc[rng.integers(len(blind))]
                yield (h, (p, r, 1325 + p * rng.random(), 0.8 * rng.random()), j)


def recover(task):
    h, trial, j = task
    p, r, epoch, b = trial
    lc, c = prepare(h, trial)
    result = vet(h, lc, c, peak(lc)[0])
    match = (
        abs(result["period"] / p - 1) < 0.002
        and abs(phase(result["t0"], p, epoch)) < result["duration_h"] / 48
    )
    det = match and result["first_fail"] != "threshold"
    return dict(
        synthetic=True,
        tic=h.name,
        period_in=p,
        radius_in=r,
        epoch_in=epoch,
        impact=b,
        replicate=j,
        match=match,
        detected=det,
        vetted=det and result["flags"] == "pass",
        **result,
    )


def summary(inj, n):
    rows = []
    for (p, r), df in inj.groupby(["period_in", "radius_in"]):
        k = int(df.vetted.sum())
        m = len(df)
        qlo = beta.ppf(0.025, k, m - k + 1) if k else 0.0
        rows.append(
            dict(
                period=p,
                radius=r,
                trials=m,
                detected=df.detected.sum(),
                vetted=k,
                efficiency=k / m,
                lower=qlo,
                upper=beta.ppf(0.975, k + 1, m - k) if k < m else 1.0,
                effective=n * k / m,
                f95=min(1.0, (1 - 0.025 ** (1 / n)) / qlo) if k else 1.0,
            )
        )
    return pd.DataFrame(rows)
