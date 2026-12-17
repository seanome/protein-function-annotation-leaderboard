# Source of the tables: a commit of seanome/2024-kmerseek-analysis that holds
# results/leaderboard/, written there by `make leaderboard-tables`.
SOURCE_REPO ?= seanome/2024-kmerseek-analysis
# 275e195e: the analysis repo's olgabot/leaderboard-query-strata (PR 164) after it merged
# 7eca428b, so one commit holds the tables with TimeTree divergence times and query_strata/.
SOURCE_COMMIT ?= 275e195e
PILEUP_COMMIT ?= 39d81ec9
# No-search baseline rows and their cost: the Sherlock run (job 48547674) on
# olgabot/no-search-baselines, PR 158 of the source repo.
NOSEARCH_COMMIT ?= 5b644dc8
NOSEARCH_PATH ?= results/leaderboard
# Best-hit transfer rows (DIAMOND, MMseqs2 against Swiss-Prot minus Mammalia): the Sherlock
# run of head job 48547660, PR 160 of the source repo. Rows, cost rows and cards were
# committed at 7ede75df; later commits add the median IoU to call_rules.parquet and the two
# figures, and leave those three files byte for byte as they were. f0802ebe redraws the
# figures with TimeTree 5 divergence times (PR 148 at 7eca428b). sha256 of each file is
# pinned in data/best_hit_pins.json.
BESTHIT_COMMIT ?= f0802ebe
# results/leaderboard/weak_hits/ (dark-set weak-hit accuracy), 2024-kmerseek-analysis PR 163
WEAK_HITS_COMMIT ?= cc33016e
# The alphabet page's tables: results/leaderboard/alphabets/, written by
# `make leaderboard-alphabets` (branch olgabot/leaderboard-alphabets until it merges).
ALPHABETS_COMMIT ?= 98e9bccb
PY ?= .venv/bin/python
# Raw downloads of the organism lookups (NCBI taxdump, UniProt, GoaT, TimeTree, AlphaFold DB);
# about 120 MB, kept outside the repository.
ORGANISM_RAW ?= $(HOME)/data/organism-page

.PHONY: tables site check serve score rescore truth known-cases

# Score one submission folder the way the pull-request workflow does: make score SUB=submissions/<name>
score:
	$(PY) scripts/score_submission.py --submission $(SUB) --out scored/$(notdir $(SUB))

# At a release: rebuild truth_contributed from the curation queue, then score every
# submission again, so each one is graded on the newly accepted wet-lab rows too.
truth:
	$(PY) scripts/truth_contributed.py build

rescore: truth
	for d in submissions/*/; do $(PY) scripts/score_submission.py --submission $$d --out scored/$$(basename $$d) || exit 1; done

# The known cases: the pairs, their sequences and decoys. Needs the network the first time;
# afterwards data/known_cases/sequences.json and alphafold.json answer for it.
known-cases:
	$(PY) scripts/known_cases.py --out data/known_cases
	$(PY) scripts/known_cases_truth.py
.PHONY: tables organism-lookups site check serve

.PHONY: tables site check serve rows release quotes-online

.PHONY: tables hardware site check serve

# Needs `ssh sherlock` (open the socket first with `ssh -fN sherlock`).
hardware:
	$(PY) scripts/read_hardware.py --data data

tables:
	$(PY) scripts/copy_tables.py --repo $(SOURCE_REPO) --commit $(SOURCE_COMMIT) --pileup-commit $(PILEUP_COMMIT) --nosearch-commit $(NOSEARCH_COMMIT) --nosearch-path $(NOSEARCH_PATH) --besthit-commit $(BESTHIT_COMMIT) --weak-hits-commit $(WEAK_HITS_COMMIT) --query-strata-commit 275e195e --alphabets-commit $(ALPHABETS_COMMIT) --out data

# Lookups only, no tool runs. The alphafold step makes about 23 calls per pre-built species
# (about an hour for 1,952 species); re-running a step resumes where it stopped.
organism-lookups:
	$(PY) -I scripts/organism/fetch.py --raw $(ORGANISM_RAW) --step taxonomy
	$(PY) -I scripts/organism/fetch.py --raw $(ORGANISM_RAW) --step swissprot
	$(PY) -I scripts/organism/fetch.py --raw $(ORGANISM_RAW) --step proteomes
	$(PY) -I scripts/organism/fetch.py --raw $(ORGANISM_RAW) --step ebp
	$(PY) -I scripts/organism/fetch.py --raw $(ORGANISM_RAW) --step timetree
	$(PY) -I scripts/organism/lookups.py --raw $(ORGANISM_RAW) relatives
	$(PY) -I scripts/organism/fetch.py --raw $(ORGANISM_RAW) --step pairs
	$(PY) -I scripts/organism/fetch.py --raw $(ORGANISM_RAW) --step alphafold
	$(PY) -I scripts/organism/lookups.py --raw $(ORGANISM_RAW) tables
	$(PY) scripts/organism/taxonomy.py --raw $(ORGANISM_RAW)

alphabet-tables:
	$(PY) scripts/copy_tables.py --repo $(SOURCE_REPO) --commit $(SOURCE_COMMIT) --alphabets-commit $(ALPHABETS_COMMIT) --alphabets-only --out data

taxonomy-index:
	$(PY) scripts/organism/taxonomy.py --raw $(ORGANISM_RAW)

gene-groups:
	$(PY) scripts/build_gene_groups.py
	$(PY) tests/test_gene_groups.py
	$(PY) tests/test_saved_gene_groups.py
	$(PY) tests/test_toxin_scores.py

site:
	$(PY) scripts/build_site.py --data data --out docs

check:
	$(PY) tests/test_gene_groups.py
	$(PY) tests/test_saved_gene_groups.py
	$(PY) tests/test_toxin_scores.py
	$(PY) tests/check_gene_groups_ui.py
	$(PY) tests/check_toxin_ui.py
	$(PY) scripts/claims.py --data data --check
	$(PY) tests/check_claims.py
	$(PY) scripts/failure_modes.py --check
	$(PY) tests/check_failure_modes.py --site docs --live
	$(PY) tests/check_build.py --data data
	$(PY) tests/check_site.py --site docs
	$(PY) tests/check_pileup.py --site docs --data data
	$(PY) tests/check_explainers.py --site docs
	$(PY) tests/check_figures.py --site docs --data data

	$(PY) tests/check_scorer.py
	$(PY) tests/check_contribute.py
	$(PY) tests/check_known_cases.py
	$(PY) tests/check_known_cases_page.py --site docs
	$(PY) tests/check_scope40.py --site docs --data data
	$(PY) tests/check_organism.py --site docs --data data --raw $(ORGANISM_RAW) --live
	$(PY) tests/check_taxonomy.py
	node tests/check_organism_fallback.cjs docs
	$(PY) tests/check_prose_all.py --site docs
	$(PY) tests/check_release.py

# The release table in the shape of schema/results_row.json, checked against it.
rows:
	$(PY) scripts/release_rows.py --data data --out build/release/results.parquet
	$(PY) scripts/validate_rows.py build/release/results.parquet

# Freeze one version: Zenodo record with a DOI, mirrored to a Hugging Face dataset.
#   make release VERSION=v1 DRY_RUN=1                       # build and print; send nothing
#   ZENODO_TOKEN=... HF_TOKEN=... make release VERSION=v1   # needs huggingface_hub==1.33.0
release:
	@test -n "$(VERSION)" || (echo "VERSION is needed, e.g. make release VERSION=v1 DRY_RUN=1"; exit 1)
	$(PY) scripts/release.py --version $(VERSION) $(if $(DRY_RUN),--dry-run)

# Fetch every author's page again and check each quote is still there (needs the network).
quotes-online:
	$(PY) scripts/fetch_quote.py --check-all

serve:
	$(PY) -m http.server -d docs 8765
