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

`data/weak_hits/` (`weak_hits.parquet`, `provenance.json`) comes from
`results/leaderboard/weak_hits/` at `WEAK_HITS_COMMIT`: for phmmer, jackhmmer, MMseqs2 and
kmerseek on the dark set of four species, how often the best hit is right in each E-value
band. It feeds the "Weak hits right" columns of Table 1 and the "Can its weak hits be
trusted?" block on every tool card. A tool with no rows there shows "not run" in grey.

The Reduced alphabets page (`alphabets.html`) reads `data/alphabets/`, copied by
`make alphabet-tables` from `results/leaderboard/alphabets/` of its own commit
(`ALPHABETS_COMMIT`, written there by `make leaderboard-alphabets`), with PR 116's
`tables/hp_borderline_residues.csv` from the same commit. `data/SOURCE.json` records that
commit as `alphabets_commit`, and the page prints it.

`data/hardware.parquet` is written in this repo by `scripts/read_hardware.py`, which reads
the run's traces, SLURM's job records (`sacct`) and node records (`scontrol show node`) on
Sherlock over `ssh sherlock`. It holds, for every task `compute.parquet` counts, the partition,
the node, and that node's CPU and GPU. The traces have no `hostname` column, so the node comes
from `sacct`. `data/hardware_provenance.json` records the commands and the date.

`data/SOURCE.json` records the commit, and every page prints it. The site never fills a gap:
where the table has no row, the page shows "—" and "not run".

## The organism pages (home page)

`index.html` asks one thing: "I work on". The species' page gives four facts, three tools in
the order to run them, and a command to copy. Pre-built pages (`organism/<species>.html`, each
with `.html.json`) cover every species on the Earth BioGenome Project target list that has a
UniProt reference proteome, plus human, mouse, yeast, E. coli and Arabidopsis. Any other
species is built in the browser by `organism/live.html#taxid=<NCBI taxon id>`, from the same
code (`docs/assets/organism.js`, which the build also runs in Node).

| fact | source |
|---|---|
| nearest species with at least 100 reviewed entries, and the million years to it | UniProt 2026_03 counts over NCBI Taxonomy; TimeTree 5 (pairwise for pre-built pages, the shared ancestor's age in the browser, because TimeTree's API cannot be called from a web page) |
| reviewed entries in the species' order and class | UniProt 2026_03 |
| share of the proteome with an AlphaFold model; mean pLDDT (estimate, from model counts in 5-point bands) | UniProt cross-references; AlphaFold DB search API |
| on the Earth BioGenome Project target list | GoaT, attribute `long_list` |

The lookups are refreshed with `make organism-lookups` (downloads go to `$HOME/data/organism-page`)
and land in `data/organism/`, with `sources.json` recording each address, release and sha256.
The leaderboard moved to `leaderboard.html`; an old link with filters after `#` is sent there.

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
- `scripts/read_hardware.py`: the node, CPU and GPU of every counted task, read on Sherlock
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

## Contributions

[CONTRIBUTING.md](CONTRIBUTING.md) has both ways in. In short:

- `data/query_sets/<name>/`: the fixed query sets a tool author runs on, with their answers
  (`scripts/make_query_set.py` copied them from the region benchmark's midi-plus run).
- `submissions/<name>/`: one folder per tool submission. `.github/workflows/score-submission.yml`
  scores a pull request that adds one, with `scripts/score_submission.py`, and posts the rows.
- `scorer/`: byte-for-byte copies of the leaderboard's scorer; `tests/check_scorer.py` checks
  their sha256 against `scorer/SOURCE.json`.
- `/contribute/truth/` (`scripts/contribute_pages.py`, `docs/assets/truth-form.js`): the
  wet-lab form. It opens a filled-in GitHub issue; `scripts/truth_contributed.py` turns accepted
  issues into `data/truth_contributed.tsv` ([docs/curation.md](docs/curation.md)).
- `docs/assets/counts.js`: the contributed-rows count for the organism page, and the Copy
  command counter for the organism and Why pages.

### Usage counts

The Copy command counter needs somewhere to store a number, and a GitHub Pages site cannot
store anything: a page can only write to GitHub with a token, and a token in a public page is
public. So the counter is off. `docs/data/counter.json` has `"endpoint": null`, the button sends
nothing, and the Why page says copies are not counted. Turning it on needs a small service
outside GitHub that keeps one number per (organism, tool set) and nothing about the visitor.
Setting `endpoint` to that service's address turns the counter on; `counts.js` then sends one
request per click, with no cookies, no referrer and no identifier, and reads the totals back
from `<endpoint>/counts`.

## Known failure modes

`failure_modes/<tool>.yaml` lists the ways a tool (or an input, such as the Pfam truth set)
is known to fail: the finding, its number, the run and commit that showed it, the PR that
reports it, what to do, and whether it is fixed (schema: `failure_modes/schema.json`). Every
entry quotes its source. `python scripts/failure_modes.py --check` fetches each PR body, PR
comment or file from GitHub and fails if a quote is not in it character for character, or a
number in a finding is not in a quote. `tests/check_failure_modes.py --live` also checks that a
wrong number fails. The `failure-modes` GitHub Action runs both on every push and weekly. The
entries show on each tool card and on `failure-modes.html`.

A claim about another group's tool quotes its authors (`author_claim`), written by
`scripts/fetch_quote.py`; the check fails when a quote no longer matches the sha256 recorded
when the page was fetched. Claims files exist for kmerseek, Foldseek, MMseqs2, phmmer and
DIAMOND.

## Submitting a tool, and frozen releases

`SUBMIT.md`: how a tool author sends a container and a Nextflow module, which the host runs on
Sherlock with a trace, and how a disputed row is rerun.

`schema/results_row.json` defines one row of a release's `results.parquet` (section 6 of the
research doc, seanome/2024-kmerseek-analysis PR 147). `make rows` builds it from `data/` and
checks it with `scripts/validate_rows.py`; CI does the same. `make release VERSION=v1 DRY_RUN=1`
builds a release and prints every upload; `ZENODO_TOKEN=... HF_TOKEN=... make release VERSION=v1`
publishes the Zenodo record (DOI) and mirrors it to the Hugging Face dataset
`seanome/protein-function-annotation-leaderboard`, then writes `releases/v1.json` to commit.

## Gene groups

The leaderboard opens a dedicated page for each gene group. Immune genes have species
and call controls, a sortable scores table, and a sortable, searchable protein list.
Toxins use a separate saved peptide-retrieval pilot, with sortable scores and explicit
annotation and reference choices.
`data/gene_groups/` freezes the annotation responses, membership, complete December pilot
calls, matching truth, and input hashes. The current human query set has 89 immune
proteins with 217 Pfam domains and no toxin-labelled proteins.

Run `make gene-groups` before `make site` to recompute the group rows.
The script first reproduces all 80 displayed pilot metrics from the complete call tables.
It then scores each group with the same scorer, retaining false positives and no-hit proteins.
Group results are a separate supplement; historical aggregate rows stay unchanged.

The pilot supplement covers Pfam, mouse and zebrafish, four December settings, and raw
or merged calls. The dedicated immune page adds validated baseline calls as described
below. The toxin page uses its own query labels and retrieval metrics. `gene-groups.html` records membership rules and the input audit.
Run `python tests/test_gene_groups.py` to check empty groups, no hits, false positives and hashes.

### Immune scores from saved baseline calls

The dedicated immune page also reads `data/gene_groups/baseline_validation.json`.
Sherlock validates each saved full-cohort call table against five original metrics
before scoring the 89 immune proteins. `scripts/rescore_saved_gene_groups.py` uses
the pinned evaluator and frozen truth/maps; it never invokes a search tool. The
original evaluator's cohort filter is applied before comparing call counts.
Failed task attempts and mismatched metrics are excluded, with reasons recorded.
Only aggregate scores and validation metadata are copied back from Sherlock.

The page checks hashes for the scorer, rescoring script, membership, truth and
maps before accepting the supplement. `tests/test_saved_gene_groups.py` checks
false-positive and no-hit denominators and rejects altered validation inputs.
The original leaderboard aggregate rows stay unchanged; the dedicated immune
page compares the November saved baseline calls with the December pilot using
the same domain-transfer rule.

### Toxin scores from saved per-query evaluations

`data/toxins/` freezes the public venom pilot's per-query evaluations, original summaries,
configuration and query metadata without sequences. `scripts/build_toxin_scores.py` checks
input hashes, count arithmetic and identical query cohorts across methods. It reproduces
1,768 original summary values before selecting toxin-labelled queries and recomputing scores.
The same output was reproduced in place on Sherlock, without searches.

Run `python scripts/build_toxin_scores.py`, then `make site`. The toxin page reports
precision at ten hits, recall at ten hits and candidate recall, separately for four
annotation comparisons and two reference policies. Queries with no positive in the
reference are excluded and counted; queries with no hits remain zero. The k-mer rows
are Python containment comparisons, not kmerseek binary searches.

See [saved toxin results audit](data/toxins/reuse_audit.md) for other surviving searches
and limitations. Tests check every displayed score and both sort directions for every
column in the immune, toxin and immune-member tables.
