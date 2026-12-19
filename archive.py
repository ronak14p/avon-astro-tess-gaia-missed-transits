"""Cached public archive queries. Each successful response is immutable."""

import datetime as dt
import hashlib
import json
import threading
import time
from pathlib import Path

import requests

RAW = Path("data/raw")
lock = threading.Lock()
offline = False
EA = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
ESA = "https://gea.esac.esa.int/tap-server/tap/sync"


def fetch(name, url, params=None, convert=None, post=False, tries=4):
    dest = RAW / name
    if dest.exists():
        return dest
    if offline:
        raise FileNotFoundError(dest)
    for i in range(tries):
        try:
            stamp = dt.datetime.now(dt.timezone.utc).isoformat()
            r = (
                requests.post(url, data=params, timeout=150)
                if post
                else requests.get(url, params=params, timeout=120)
            )
            r.raise_for_status()
            data = r.content
            if data.lstrip().startswith((b"<!DOCTYPE", b"<html", b"<?xml")):
                raise ValueError(data[:250])
            saved = convert(data) if convert else data
            sha = lambda b: hashlib.sha256(b).hexdigest()
            row = dict(
                path=name,
                utc=stamp,
                endpoint=url,
                method=r.request.method,
                query=params or url,
                bytes=len(data),
                response_sha256=sha(data),
                saved_sha256=sha(saved),
            )
            with lock:
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes(saved)
                with (RAW / "QUERY_LOG.jsonl").open("a") as f:
                    print(json.dumps(row), file=f)
            return dest
        except Exception as e:
            if i == tries - 1:
                raise
            print(name, str(e)[:140], flush=True)
            time.sleep(2 ** (i + 1))


def tap(name, service, sql, **kwargs):
    p = (
        {"query": sql, "format": "csv"}
        if service == EA
        else dict(
            REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql, MAXREC=500000
        )
    )
    return fetch(name + ".csv", service, p, **kwargs)


def catalogs():
    tap(
        "confirmed",
        EA,
        "select distinct tic_id,hostname,ra,dec from ps where default_flag=1",
    )
    tap(
        "toi",
        EA,
        "select tid,toi,tfopwg_disp,pl_orbper,pl_tranmid,pl_trandep,pl_trandurh from toi",
    )


if __name__ == "__main__":
    catalogs()


def products(s):
    import re

    path = fetch(
        f"lc{s}.txt",
        f"https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_{s}_lc.sh",
    )
    return {
        int(t): u
        for t, u in re.findall(r"-s000\d-(\d+)-\S+fits (https[^\s]+)", path.read_text())
    }


def tic(ids, n):
    req = {
        "service": "Mast.Catalogs.Filtered.Tic",
        "params": {
            "columns": "ID,ra,dec,Tmag,GAIA,rad,mass,Teff,logg,contratio,pmRA,pmDEC",
            "filters": [dict(paramName="ID", values=list(map(str, ids)))],
        },
        "format": "json",
        "pagesize": 10000,
        "page": 1,
    }
    return fetch(
        f"tic{n}.json",
        "https://mast.stsci.edu/api/v0/invoke",
        {"request": json.dumps(req)},
        post=True,
    )


def tic_table():
    import pandas as pd

    ids = sorted(products(1).keys() & products(2).keys())
    rows = []
    for i in range(0, len(ids), 500):
        chunk = ids[i : i + 500]
        if not (RAW / f"tic{i // 500}.json").exists():
            time.sleep(1)
        p = tic(chunk, i // 500)
        data = json.loads(p.read_bytes())
        assert data["status"] == "COMPLETE" and set(
            x["ID"] for x in data["data"]
        ) <= set(chunk)
        rows.extend(data["data"])
    return pd.DataFrame(rows).set_index("ID").sort_index()


def ctoi():
    def compact(data):
        import io

        import pandas as pd

        return (
            pd.read_csv(io.BytesIO(data), encoding="latin1", dtype=str)
            .iloc[:, :32]
            .to_csv(index=False)
            .encode()
        )

    return fetch(
        "ctoi.txt",
        "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv",
        convert=compact,
    )


def compact_fits(content, ident, s):
    import io

    import numpy as np
    from astropy.io import fits

    with fits.open(io.BytesIO(content)) as h:
        head = h[0].header
        assert (
            head["TICID"] == ident
            and head["SECTOR"] == s
            and h[1].header["BJDREFI"] == 2457000
        )
        cols = [
            "TIME",
            "QUALITY",
            "PDCSAP_FLUX",
            "SAP_FLUX",
            "MOM_CENTR1",
            "MOM_CENTR2",
        ]
        buf = io.BytesIO()
        d = {
            x: h[1]
            .data[x]
            .astype("f8" if x == "TIME" else "i4" if x == "QUALITY" else "f4")
            for x in cols
        }
        np.savez_compressed(
            buf, **d, CROWDSAP=h[1].header["CROWDSAP"], TIC=ident, sector=s
        )
        return buf.getvalue()


def acquire(job):
    ident, s, url = job
    p = fetch(f"lc/{ident}_{s}.npz", url, convert=lambda b: compact_fits(b, ident, s))
    if not offline:
        time.sleep(0.35)
    return p


def exofop():
    def compact(data):
        import io

        import pandas as pd

        return (
            pd.read_csv(io.BytesIO(data), encoding="latin1", dtype=str)
            .iloc[:, :32]
            .to_csv(index=False)
            .encode()
        )

    return fetch(
        "exofop.csv",
        "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv",
        convert=compact,
    )


def strip_header(data):
    return b"".join(l for l in data.splitlines(True) if b"@" not in l)
