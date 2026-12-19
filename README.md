# Searching two TESS sectors for uncatalogued transits

Ronak Patel, Avon Labs (ronak@avonlabs.com) · Public archive snapshot of 19 December 2026

**No unlisted candidate passed every cut.** Of 300 unlisted stars, 25 produced 38 above-threshold fits across two passes. Only TIC 349275562 reached the final field test. Its two fits failed the Gaia flux test and did not persist convincingly at fixed timings in Sectors 3–6. The comparison sample contained 26 TOI and five CTOI hosts. Both known TOI-119 periods were recovered before the same conservative field veto. See [the paper](paper/main.pdf) and [the complete signal list](tables/signals.csv).

## Reproduction

Run from the directory containing this file. The reference build used Linux x86-64, CPython 3.14.8, the pinned wheels, Tectonic 0.17.0 and Poppler. Six worker processes are used by default. The analysis limits array-library threads to one per worker. A first-time environment needs a package source and TeX resources. The following setup is unnecessary in a prepared environment.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
tectonic --outdir .venv paper/main.tex
```

The last command primes the TeX cache. To verify the delivered package without changing its outputs, first run

```sh
sha256sum -c SHA256SUMS.txt
.venv/bin/python verify.py --offline
```

The verifier checks the manifest, requires a one-to-one correspondence between cached files and query records, recomputes the selection, all period searches, injection trials, limits, panels and numeric manuscript fields in a temporary tree, and compares the regenerated files with the originals. It also checks independent scientific invariants and compiles with Tectonic's cache-only option. It compares all 13 pages of extracted text against the delivered PDF. The manifest authenticates the delivered PDF bytes separately because a new typeset file may have different metadata. The verifier returns nonzero on failure.

Byte identity requires the exact versions in `requirements.txt`, including pandas 3.1.2. The verifier compares bytes first and requires identical CSVs with the pinned pandas. With another pandas version, it reports each CSV that needs a numeric comparison because the bytes differ. Only floating-point fields may differ (relative tolerance `1e-9`, zero absolute tolerance). Headers, row order, missing fields, integer counts, identifiers and text must match exactly. This exception never applies to manifest checks, figures, TeX or extracted PDF text.

To regenerate the outputs in place, run

```sh
.venv/bin/python run_pipeline.py --offline
SOURCE_DATE_EPOCH=1797681600 tectonic -C paper/main.tex
```

Use `--workers 1` for serial processing. The script generates the numerical tables, PNGs and main TeX source. Typesetting is a separate step. The offline flag prohibits missing archive fetches. The online mode requests missing records only. To acquire a new snapshot, use a separate copy with an empty data/raw directory. The catalogues change over time. The source and tests describe this frozen experiment and must be reassessed for another draw, in particular if any unlisted signal survives. Do not mix new catalogue queries with old cone batches.

## Archive records

* [Query ledger](data/raw/QUERY_LOG.jsonl) records 870 data responses with UTC request times, query parameters or product URLs, HTTP method, input size and separate SHA-256 digests of response and saved content. The data-bearing snapshot contains 818 compact light curves. Connectivity probes and HTTP error pages are outside the scientific cache.
* [MAST](https://archive.stsci.edu/tess/bulk_downloads.html) sector lists are preserved as text and parsed as data. The software never executes downloaded shell scripts. The two-sector draw has 405 pairs. Eight additional light curves cover two diagnostic stars in Sectors 3–6. Each NPZ retains the original cadences with TIME (float64), QUALITY (int32), PDCSAP_FLUX and SAP_FLUX (float32), plus CROWDSAP, sector and TIC. Both moment centroids (MOM_CENTR1 and MOM_CENTR2) were downcast from float64 to float32. Full FITS products were discarded after extraction.
* Fifteen MAST TIC response batches cover the common product identifiers. The [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/TAP/) queries use distinct default planet host rows from ps and a TOI snapshot. The [ExoFOP](https://exofop.ipac.caltech.edu/tess/) TOI and CTOI downloads retain the first 32 columns without free-form user notes. The ExoFOP TOI list independently checks membership. TOI and CTOI periods are taken from the archive and ExoFOP respectively.
* [ESA Gaia DR3](https://gea.esac.esa.int/archive/) was accessed in small synchronous TAP batches of up to 20 cones of radius 61 arcsec after an upload query stalled. Matching uses a 60 arcsec circle centred on the recovered star. The extra arcsecond allows for coordinate propagation error. DR3 identifiers are text strings. Use a string dtype to prevent rounding when importing into spreadsheets. The variable classifier and eclipsing-binary queries are also cached.
* The Strasbourg VizieR routes returned errors or stalled. The [Harvard VizieR mirror](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJS/258/16) returned all 4,584 TESS EB records. Contact lines were removed from the header. SIMBAD TAP and direct lookup returned HTTP 404 at Strasbourg and HTTP 504 at Harvard. The SIMBAD field is therefore unavailable throughout. Neither an unclassified Gaia source nor an absent EB match establishes that a star is single.

## Files and conventions

| Path | Interpretation |
| --- | --- |
| archive.py, cones.py, select_stars.py | Request logging, TIC filtering, Gaia geometry, sample and catalogues |
| search.py, trials.py | Segmentation, BLS, vetoes, synthetic transit models and conditional limits |
| graphics.py, manuscript.py, paper/template.tex | Recomputed figures and paper values |
| tables/selection.csv, sample.csv, neighbors.csv | Counts at each sample cut, full draw, Gaia neighbours within 60 arcsec |
| tables/catalog.csv | Known entries including out-of-band periods and excluded hosts |
| tables/vetting.csv, signals.csv, candidates.csv | All 361 fits, 46 above-threshold fits and the header-only unlisted survivor table |
| tables/funnel.csv | Cumulative passing fits and stars by group. Iteration zero combines both passes |
| tables/modulation.csv | Per-sector Lomb–Scargle peaks of quality-zero unflattened data for threshold hosts |
| tables/followup.csv | Fixed-window depths. Sector zero pools Sectors 3–6 without retuning |
| tables/synthetic_injections.csv, recovery.csv | Synthetic trials only and per-cell performance with conservative confidence limits |

Within the search tables, period and t0 are days and BTJD respectively. Duration is in hours, depths and per-bin scatter in ppm, and estimated radius in Earth radii. A flux ratio is relative to the host. The neighbor_ppm column is the maximum two-source disappearance depth for the brightest measured neighbour. Gaia positions are degrees and local offsets are arcseconds. Odd/even, secondary and centroid statistics use empirical comparison scales. Flags are pipe-delimited failures, ordered as in the funnel. Catalog_match identifies the nearest period within tolerance and ephemeris_match also requires agreement in phase. The comparison designation is assigned at the star level.

## Interpretation

The draw seed is 1907. Injection seed 552211 gives 720 synthetic profiles on 276 real stars, sampled with replacement. Only first-pass matches receive injection credit. Of 544 matched peaks, 138 passed all cuts. At eight Earth radii and 3.6 days, 34 of 80 passed, giving a model-dependent pointwise 95% upper bound of 3.88% on the fraction hosting an additional transiting signal in this selected sample for impact parameters drawn uniformly on [0, 0.8). The neighbour veto rejected 44 of the 79 matched peaks in this cell. In recovery.csv, f95 is a fraction and 1 denotes an uninformative cap. These bounds do not include geometric corrections, systematic uncertainty in stellar properties or simultaneous coverage of all cells. The trapezoids leave centroids unchanged, and the equal-throughput Gaia G test ignores aperture geometry and colour. Pixel-level localization and follow-up would be required for classification. No synthetic row is counted as a sky detection.
