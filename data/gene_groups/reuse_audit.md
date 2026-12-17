# Saved predictions for immune-gene rescoring

## Completed validation

Sherlock job 56195347 reproduced five original metric values for each of 142 call tables from 71 completed tasks (710 comparisons), then recomputed their scores on the 89 immune proteins and 217 Pfam domains. All 142 passed with absolute tolerance 1e-10. No searches were run. Two failed mouse reseek attempts remain excluded.

The frozen [validation report](baseline_validation.json) records original, reproduced and immune scores, input hashes, call counts and software versions. The largest absolute difference was 2.220446049250313e-16. The original evaluator filters calls by the truth cohort before computing scores. Applying that same filter accounts for a few extra HH-suite calls outside the 998 scored proteins; their counts are recorded as `n_outside_cohort`.

The dedicated immune page now combines these results with the validated December pilot. Both use projected domain boundaries. The historical general-leaderboard rows use a different call rule and remain unchanged.

## Initial audit (before validation)

Checked on 17 December 2026. No searches were run and no new immune scores are published by this audit.

Complete-task Pfam call files survive for seven methods across all nine benchmark species, and for reseek across eight species. They are candidates for rescoring without searches. They still need full-table validation and reproduction of their original metrics before entering the leaderboard.

| Method | Completed species | Saved calls |
|---|---:|---|
| MMseqs2 sequence search | 9 | raw and deduplicated |
| MMseqs2 iterative search | 9 | raw and deduplicated |
| phmmer | 9 | raw and deduplicated |
| jackhmmer | 9 | raw and deduplicated |
| HHblits | 9 | raw and deduplicated |
| Foldseek | 9 | raw and deduplicated |
| ProstT5 | 9 | raw and deduplicated |
| reseek | 8 | raw and deduplicated; mouse excluded pending validation |

The nine species are mouse, chicken, zebrafish, Ciona, fly, worm, yeast, Arabidopsis and E. coli. There are 142 call files from 71 completed tasks. Two failed mouse reseek attempts also retain four call files and their metric files; task failure prevents treating those as validated results. The two attempts differ in size.

## Where the files survived

The historical published `data/midi-plus/results/calls` folder contains only `hmmscan.direct.all.calls.parquet`. The published raw-region folders are empty. Searching the exact scorer task hashes in the November 10 trace found the other methods under `run-midi-plus/work`. The machine-readable [audit](reuse_audit.json) records every path, task status, size, and input check.

Every one of the 146 inspected files has the Parquet start and end markers and an accompanying metric file. This checks file presence and basic format, not row completeness or metric correctness. The audit covers the November 10 midi-plus trace and the published result directories; it is not a search of all Sherlock storage or backups. FoldDisco has no reusable result established by this audit.

## Remaining validation before scoring

The scorer tasks' Pfam truth and domain-map links are broken. The leaderboard already has a frozen human truth table and maps for all nine species under `data/query_sets/human_midi_plus/truth/pfam/`. Establish that these are the matching inputs by reproducing each saved whole-cohort metric before selecting the 89 immune proteins. Preserve false-positive calls and no-hit proteins. Do not treat the old aggregate scores or pile-up examples as complete per-protein results.

The November command uses projected transfer, minimum overlap 0.5, strict IoU 0.8 and both deduplication modes. Its evaluator must be matched to that run; the newer pilot evaluator cannot be assumed interchangeable. The saved hmmscan calls are a separate direct-Pfam reference, not a species-to-species search.

Automatic approval review rejected a proposed local copy of a sample because its data classification was not established. Inspection continued in place and exported only file metadata. No full Parquet read or metric reproduction was performed. The next step is to validate and rescore these saved calls in place on Sherlock, with the frozen matching truth and original evaluator. No new search is indicated by the surviving files for the 71 completed tasks.
