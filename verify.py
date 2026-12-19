"""Verify the frozen survey in a separate output tree. No network requests."""

import argparse
import csv
import hashlib
import json
import math
import os
import subprocess
import tempfile
from pathlib import Path
import run_pipeline as rp


def require(ok, reason):
    if not ok:
        raise RuntimeError(reason)


def digest(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def provenance():
    entries = [
        json.loads(x) for x in (rp.ar.RAW / "QUERY_LOG.jsonl").read_text().splitlines()
    ]
    raw = {
        p.relative_to(rp.ar.RAW).as_posix() for p in rp.ar.RAW.rglob("*") if p.is_file()
    }
    require(
        len(entries) == len(raw) - 1
        and {e["path"] for e in entries} == raw - {"QUERY_LOG.jsonl"},
        "Archive ledger coverage",
    )
    for e in entries:
        require(
            e["utc"].endswith("+00:00")
            and e["query"]
            and e["endpoint"].startswith("https://"),
            "Missing provenance",
        )
        require(
            digest(rp.ar.RAW / e["path"]) == e["saved_sha256"],
            "Cache mismatch " + e["path"],
        )
    print(
        f"Ledger PASS | {len(entries)} responses, {sum(e['path'].endswith('.npz') for e in entries)} compact light curves"
    )


def validate(t):
    pd = rp.pd

    def read(name):
        return pd.read_csv(
            t / "tables" / f"{name}.csv", dtype={"source_id": str, "catalog_match": str}
        )

    s = read("sample")
    blind = s.loc[s.selected & (s.population == "blind")]
    require(
        len(blind) == 300 and blind.tic.is_unique and blind.source_id.is_unique,
        "Blind cohort",
    )
    require(
        not blind[["toi", "ctoi", "gaia_eb", "eb", "exofop"]].any().any(),
        "Listed object in blind cohort",
    )
    require(blind.ps_arcsec.min() > 10 and blind.ruwe.max() < 1.4, "Host screen")
    v = read("vetting")
    q = v[(v.first_fail != "threshold") & (v.population == "blind")]
    require(len(q) == 38 and q.tic.nunique() == 25, "Blind peak count")
    require(
        set(q.loc[q["flags"] == "blend", "tic"]) == {rp.REJECT}
        and read("candidates").empty,
        "Survivor set",
    )
    matches = v.loc[v.ephemeris_match & (v.population == "TOI"), "catalog_match"]
    require(sorted(matches) == ["119.01", "119.02"], "Catalogue ephemerides")
    h = read("followup")
    h = h[h.sector == 0]
    require(
        (h[h.tic == rp.CONTROL].depth > 6 * h[h.tic == rp.CONTROL].noise).all(),
        "Later TOI timings",
    )
    require(
        (h[h.tic == rp.REJECT].depth.abs() < h[h.tic == rp.REJECT].noise).all(),
        "Later rejected timings",
    )
    inj = read("synthetic_injections")
    require(
        inj.synthetic.all() and len(inj) == 720 and inj.vetted.sum() == 138,
        "Synthetic recoveries",
    )
    require(
        inj.tic.isin(blind.tic).all() and inj.detected.sum() == 544, "Injection draws"
    )
    for r in read("recovery").itertuples():
        cell = inj[(inj.period_in == r.period) & (inj.radius_in == r.radius)]
        require(
            len(cell) == 80
            and len(cell[cell["match"] & (cell["flags"] == "pass")]) == r.vetted,
            "Grid cell",
        )
        if r.f95 < 1:
            require(
                abs((1 - r.f95 * r.lower) ** len(blind) - 0.025) < 1e-9,
                "Zero-count inversion",
            )
    print(
        "Results PASS | 300 blind stars, 38 threshold peaks, 0 survivors, both TOI-119 periods"
    )
    print("Injections PASS | 720 synthetic trials, 544 matched peaks, 138 accepted")


def compare_csv(reference, rebuilt):
    """Allow roundoff only in floating columns, never in catalogue identifiers."""
    ids = ("tic", "source_id", "label", "catalog_ids", "catalog_match")
    frame = rp.pd.read_csv(reference, dtype=dict.fromkeys(ids, str))
    floats = set(frame.select_dtypes(include="floating"))
    with reference.open(newline="") as left, rebuilt.open(newline="") as right:
        expected, actual = csv.reader(left), csv.reader(right)
        names = next(expected)
        require(names == next(actual), f"CSV header mismatch {reference}")
        for line, (a, b) in enumerate(zip(expected, actual, strict=True), 2):
            for name, x, y in zip(names, a, b, strict=True):
                if x == y:
                    continue
                require(
                    name in floats
                    and x != ""
                    and y != ""
                    and math.isclose(float(x), float(y), rel_tol=1e-9, abs_tol=0),
                    f"CSV mismatch {reference}:{line} {name}: {x!r} vs {y!r}",
                )


def check():
    manifest = Path("SHA256SUMS.txt")
    lines = manifest.read_text().splitlines()
    for ln in lines:
        sha, file = ln.split("  ", 1)
        require(sha == digest(Path(file)), "Manifest mismatch " + file)
    print(f"Digests PASS | {len(lines)} files")
    provenance()
    with tempfile.TemporaryDirectory(dir=".venv") as tmp:
        dest = Path(tmp)
        rp.run(dest, True)
        pins = Path("requirements.txt").read_text().splitlines()
        pinned = f"pandas=={rp.pd.__version__}" in pins
        for folder in ("tables", "figures"):
            files = list(Path(folder).glob("*"))
            require(
                {p.name for p in files} == {p.name for p in (dest / folder).glob("*")},
                "Output set " + folder,
            )
            identical = 0
            for file in files:
                if digest(file) == digest(dest / file):
                    identical += 1
                elif folder == "tables" and file.suffix == ".csv" and not pinned:
                    compare_csv(file, dest / file)
                    print(f"Numeric fallback PASS | {file} (pandas {rp.pd.__version__})")
                else:
                    raise RuntimeError("Reproduction mismatch " + str(file))
            print(f"{folder.capitalize()} PASS | {identical}/{len(files)} byte-identical files")
        validate(dest)
        require(
            digest(Path("paper/main.tex")) == digest(dest / "paper/main.tex"),
            "Manuscript values",
        )
        tex = subprocess.run(
            ["tectonic", "-C", "paper/main.tex"],
            cwd=dest,
            env={**os.environ, "SOURCE_DATE_EPOCH": "1797681600"},
            capture_output=True,
            text=True,
        )
        require(tex.returncode == 0 and "Overfull" not in tex.stderr, tex.stderr[-900:])

        def pdftext(path):
            return subprocess.check_output(["pdftotext", "-layout", str(path), "-"])

        pdf = pdftext(dest / "paper/main.pdf")
        require(
            pdf == pdftext("paper/main.pdf") and pdf.count(b"\x0c") == 13,
            "PDF text or page count",
        )
        title = pdf.split(b"\x0c", 1)[0].splitlines()
        info = subprocess.check_output(["pdfinfo", "paper/main.pdf"], text=True)
        metadata = dict(line.split(":", 1) for line in info.splitlines() if ":" in line)
        require(
            b"Ronak Patel" in title
            and b"Avon Labs" in title
            and b"ronak@avonlabs.com" in title
            and metadata.get("Author", "").strip() == "Ronak Patel",
            "Paper byline or PDF author",
        )
        print("Paper PASS | identical TeX source and extracted text across 13 pages")
    print("PASS | offline reconstruction complete")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--offline", action="store_true", required=True)
    parser.parse_args()
    check()
