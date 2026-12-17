# Protein annotation leaderboard

![claims](https://seanome.github.io/protein-function-annotation-leaderboard/badges/claims-kmerseek.svg)

Which tool finds the known domains and features of a protein, and what does it cost to run?
A static site, served by GitHub Pages from `docs/`:
https://seanome.github.io/protein-function-annotation-leaderboard/

## Where the numbers come from

`data/` holds four files copied from one commit of
[seanome/2024-kmerseek-analysis](https://github.com/seanome/2024-kmerseek-analysis), folder
`results/leaderboard/`, where `make leaderboard-tables` writes them:

| file | holds |
|---|---|
| `results.parquet` | Fmax, AUPRC, median IoU and counts per truth set, dedup, tool, setting, relative and stratum |
| `compute.parquet` | CPU-hours and peak memory of each search, from the run's Nextflow task records |
| `coverage.md` | tool by stratum: measured or not run |
| `provenance.json` | sha256 of every input and output |
| `no_search_baselines.parquet` | the no-search baseline rows (Kyte-Doolittle, IUPred, metapredict, SEG, Pfam family frequency); `applicable` False marks a cell shown as "not applicable". Copied from its own commit and folder (`NOSEARCH_COMMIT`, `NOSEARCH_PATH` in the Makefile) |
| `no_search_compute.parquet` | the baselines' run time per 1,000 queries, once the Sherlock run has a trace |

`data/SOURCE.json` records the commit, and every page prints it. The site never fills a gap:
where the table has no row, the page shows "—" and "not run".

## Build and check

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
```

```bash
make tables SOURCE_COMMIT=<commit of 2024-kmerseek-analysis>
```

```bash
make site
```

```bash
make check
```

`make check` renders every filter combination in headless Chrome (the installed Google
Chrome, through Playwright) and compares every number and every "—" with the parquet files,
then runs the prose checker on every page.

## Layout

- `scripts/copy_tables.py`: copies `results/leaderboard/` from a commit, checks the sha256 sums
- `scripts/build_site.py`: writes `docs/` from `data/`
- `scripts/tools.py`: what each tool compares, needs, and was run with (read from the run itself)
- `docs/assets/`: stylesheet, page script, Fantasque Sans Mono 1.8.0 (SIL Open Font License)
- `tests/check_site.py`, `tests/check_prose_all.py`: the checks above

## Claims

`claims/<tool>.yaml` lists a tool's claims, each with the result that would retire it
(schema: `claims/schema.json`). `scripts/claims.py` sets each status from its test: table
tests are recomputed from `data/results.parquet`, record tests must quote the experiment
inventory (`data/experiments.json`, from seanome/2024-kmerseek-analysis PR 97) exactly. The
`claims` GitHub Action runs `python scripts/claims.py --check` on every push; the build writes
`docs/badges/claims-<tool>.svg`.

## December 2026 pilot supplement

The separate **kmerseek 0.6.0-rc1 (pilot)** entry adds four extended settings against mouse and zebrafish, scored against Pfam for 998 human queries. The historical rows retain their original run and evaluator. This is a pilot supplement, not a replacement for the full benchmark.

`data/midi06-pilot/metrics.parquet` and `trace.tsv` are the measured inputs. Run `python scripts/import_midi06.py` and then `make site` to rebuild. The import keeps only the all-query split and the existing all, identity, and feature-length views. It checks uniqueness, matching truth-instance counts, and completed search and index tasks. Selection and heldout splits never enter the all-query view. Missing species and truth sets remain unmeasured.

Costs follow the published site's convention: reserved cores times elapsed time, averaged across the two searched targets and scaled to 1,000 queries. Database builds appear separately. Source hashes, code commit and controller are recorded in `data/SOURCE.json`. `tests/test_midi06_import.py` compares every imported metric with the source and checks a cost calculation independently.
