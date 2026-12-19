import numpy as np
import pandas as pd

import archive as ar


def cones(df, n):
    parts = []
    for _, r in df.iterrows():
        a = r.ra + 16 * r.pmRA / (3.6e6 * np.cos(np.deg2rad(r.dec)))
        b = r.dec + 16 * r.pmDEC / 3.6e6
        parts.append(
            f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{a:.9f},{b:.9f},0.01694445))"
        )
    sql = (
        "SELECT source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,ruwe,non_single_star,phot_variable_flag,parallax_over_error FROM gaiadr3.gaia_source WHERE "
        + " OR ".join(parts)
    )
    return ar.tap(f"cones{n}", ar.ESA, sql)


def field(df):
    import time

    out = []
    for n, i in enumerate(range(0, len(df), 20)):
        f = ar.RAW / f"cones{n}.csv"
        if not f.exists():
            time.sleep(1)
        d = pd.read_csv(cones(df.iloc[i : i + 20], n), dtype={"source_id": str})
        assert 0 < len(d) < 500000
        out.append(d)
    return pd.concat(out).drop_duplicates("source_id")


def gaia_eb(stars):
    ids = stars.source_id.tolist()
    out = []
    for n, i in enumerate(range(0, len(ids), 130)):
        sql = (
            "SELECT source_id,frequency FROM gaiadr3.vari_eclipsing_binary WHERE source_id IN ("
            + ",".join(ids[i : i + 130])
            + ")"
        )
        out.append(
            pd.read_csv(
                ar.tap("gaiaeb" + str(n), ar.ESA, sql), dtype={"source_id": str}
            )
        )
    return pd.concat(out)


def variables(stars):
    ids = stars.loc[stars.phot_variable_flag == "VARIABLE", "source_id"].tolist()
    return pd.read_csv(
        ar.tap(
            "classes",
            ar.ESA,
            "SELECT source_id,best_class_name,best_class_score FROM gaiadr3.vari_classifier_result WHERE source_id IN ("
            + ",".join(ids)
            + ")",
        ),
        dtype={"source_id": str},
    )
