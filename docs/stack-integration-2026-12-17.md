# Stack integration, 17 December 2026

The 24 pull requests selected in the stack are combined on top of main at
`3512e92346282eea8badceb7b4086f5aa7cfe8dd`. Merge commits preserve every original
head. PRs 26, 27, 28, and 43 were outside the selected stack and are excluded.

The combined site keeps the organism home page, the leaderboard at `leaderboard.html`,
all feature pages, and the December kmerseek pilot already on main. Table 1 estimates
search cost for 50k proteins (20k protein-coding genes, 2.5 isoforms/gene). The calculator
scales search cost to its own protein count. It excludes database construction and
query-side ProstT5 prediction; these costs are described separately.

Integration repairs include calculator scaling and baseline fields, omission of
not-applicable baselines from calculator choices, current coverage counts in JSON,
leaderboard links after the home-page move, and distinct numbering for the known-case
matrix (Figure 22). All HTML pages now have JSON exports, including the contribution
forms, known cases, and the live organism page. Generated pages were rebuilt from the combined sources.

## Original PR heads

| PR | Head | Change |
|---|---|---|
| [PR 3](https://github.com/seanome/protein-function-annotation-leaderboard/pull/3) | `19412377660a960c12b1ad64d6625fa500d3dfee` | Region pile-up page (Figures 3 and 4) |
| [PR 4](https://github.com/seanome/protein-function-annotation-leaderboard/pull/4) | `3d7876d3f5c7891eb64a7698ecd3c7684c68d950` | Read the leaderboard from PR 148's long tables |
| [PR 5](https://github.com/seanome/protein-function-annotation-leaderboard/pull/5) | `97e41d18ae83e16958cd3d271f7ac1c7c9e13baf` | Claims card for kmerseek, and a filterable tool cards index |
| [PR 6](https://github.com/seanome/protein-function-annotation-leaderboard/pull/6) | `153b1ca3fa965d7c79aa935e4f4705cde2dcbcec` | Leaderboard first: table above the fold, choices in a drop-down |
| [PR 7](https://github.com/seanome/protein-function-annotation-leaderboard/pull/7) | `8b7ac003e2bb34aa5d1a67e37c719ac9cc57996d` | Compare two columns: pick both axes of the cost figure |
| [PR 8](https://github.com/seanome/protein-function-annotation-leaderboard/pull/8) | `862b4cf094e299a9d1469f43c2f01ebe8cc42d65` | Definitions beside each score, and a "How the scores work" page |
| [PR 9](https://github.com/seanome/protein-function-annotation-leaderboard/pull/9) | `086cef60dd6213ee4aaec128a8be05fbb916bafa` | Fix 24 correctness findings: IoU wording, MMseqs2 build cost, URL hash, dark-mode colours, deterministic builds |
| [PR 10](https://github.com/seanome/protein-function-annotation-leaderboard/pull/10) | `ffd3c0cd9e482affc3e804fc279cfd309035d3cf` | Data first on every page: one row per tool, a computed answer, bars per relative, pile-up result first |
| [PR 11](https://github.com/seanome/protein-function-annotation-leaderboard/pull/11) | `b359d91cdcdc90a27395f25de00016e7c2c22737` | Plain words for each column; draggable IoU call and cost numbers |
| [PR 13](https://github.com/seanome/protein-function-annotation-leaderboard/pull/13) | `5c2cf2eceb5cd02927fea6669470d561fedaa011` | Why this project: a four-screen page for funders, from measured numbers |
| [PR 16](https://github.com/seanome/protein-function-annotation-leaderboard/pull/16) | `371e9cccfbd495ede12bc112607069375c8ec67a` | Two ways in: scored tool submissions and a wet-lab truth form |
| [PR 17](https://github.com/seanome/protein-function-annotation-leaderboard/pull/17) | `20e51f3ad96525e7d5c9f4f0a4fdb4fdf7bcb464` | Seven figures: Fmax by distance, identity and feature type; who found which region |
| [PR 18](https://github.com/seanome/protein-function-annotation-leaderboard/pull/18) | `b9f04812b740c0902c96dbd47858cdb80593840c` | Submission guide, authors' quoted claims for four tools, results-row schema and make release |
| [PR 19](https://github.com/seanome/protein-function-annotation-leaderboard/pull/19) | `20ebe7b71f5667fdd3551f3e3a400e0e98156fe0` | Known failure modes on every tool card, each quoted from its source |
| [PR 20](https://github.com/seanome/protein-function-annotation-leaderboard/pull/20) | `1c32dbca5517cc47d0368cae99079d15ebb00ffe` | Reduced alphabets page: evidence per position, kappa and usable k for 19 alphabets |
| [PR 21](https://github.com/seanome/protein-function-annotation-leaderboard/pull/21) | `fdaa264a2642c148ea212f48a4935ccc8925b359` | No-search baselines in Table 1: pinned under the search tools, not applicable where they cannot score |
| [PR 22](https://github.com/seanome/protein-function-annotation-leaderboard/pull/22) | `4a33f5b5ffb8fbc05cc90f4b76f1ee522958c1a0` | Organism page: type a species, get four facts, three tools and a command |
| [PR 23](https://github.com/seanome/protein-function-annotation-leaderboard/pull/23) | `157d0d32a5299152aee7eeedd05d7f26d673ae32` | Cost calculator for a proteome and a budget, and the hardware line on tool cards |
| [PR 24](https://github.com/seanome/protein-function-annotation-leaderboard/pull/24) | `7d47e434fbf2adcfde169c09af4b127d637ad575` | Weak hits right: leaderboard columns and a card block from the dark set |
| [PR 25](https://github.com/seanome/protein-function-annotation-leaderboard/pull/25) | `e2a09d9e0be1740648780683ec1c8f7ba9d40696` | Filter rows for eight subsets an annotator can compute, and the commands on Methods |
| [PR 29](https://github.com/seanome/protein-function-annotation-leaderboard/pull/29) | `895b3b610350ce053d106e2413688332193c48af` | SCOPe40 ranking page: Foldseek, MMseqs2 and kmerseek scored per query with LoL-align's denominators |
| [PR 30](https://github.com/seanome/protein-function-annotation-leaderboard/pull/30) | `fd2e006d8e9e1647df82c30150058c3a1df1cc9e` | Known cases: fourteen protein pairs proven in a laboratory, and what each tool does with them |
| [PR 34](https://github.com/seanome/protein-function-annotation-leaderboard/pull/34) | `b88baec27d594af9cd17ddedab2bf299c490883c` | Table 2: best-hit transfer rows in their own group, with the call rule named |
| [PR 46](https://github.com/seanome/protein-function-annotation-leaderboard/pull/46) | `007eaf61cd7e238fd5ac537d4eee14104b43068e` | Estimate cost per 50k proteins, including isoforms |

## Validation

- Site build: 1,952 organism pages, 33 leaderboard tool-setting rows, 10 tool cards.
- All 24 captured PR heads are ancestors of the integration branch.
- All 26 checksums in `data/SOURCE.json` match their files.
- Claims, failure-mode checks (including live quoted sources), deterministic build,
  pile-up, explainers, contribution workflow, submission scoring, known cases,
  SCOPe40, release export and offline organism fallback checks passed.
- Figure checks matched 354 hover values to the source results.
- Organism pages matched 145 comparisons with local source snapshots.
- Browser smoke check: phmmer search costs $0.018587953685148075 for 1,000 proteins,
  $0.9293976842574038 for 50,000, and $1.8587953685148075 for 100,000. No page errors.
- Prose checks passed across all generated HTML pages.
- Exhaustive leaderboard browser check passed: 5,856 filter combinations, 96 every-setting
  views, 18,048 plot renders, 218,002 numeric comparisons, and 1,650 calculator values.
- GitHub checks passed on the final source-code commit `996620bb`; this final commit
  only records the completed validation.
- External live organism lookups did not finish within the test's 180-second timeout.
  This is not counted as a pass; pre-built pages and offline fallback checks passed.

The integration is not a fresh line-by-line review of all historical changes. Existing
upstream data snapshots remain pinned; no scientific searches were rerun.
