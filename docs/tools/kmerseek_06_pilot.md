# kmerseek 0.6.0-rc1 (pilot)

Exact k-mer seeds in the original or reduced amino-acid alphabet, extended across mismatches.

## Will it work for you?

1. **Is the closest same-family domain in the relative you will search at least 40% identical, for most of your proteins?** If yes, Fmax here is 40–60% 0.272 (n = 563), 60–100% 0.692 (n = 1,289). If no, 20–30% 0.000 (n = 93), 30–40% 0.035 (n = 165). (Pfam truth set, raw calls, zebrafish (435 Mya) as the relative searched, setting dayhoff6, k = 9; subsets with at least 30 true instances.)
2. **Are the features you care about longer than 60 residues?** If yes, Fmax here is 61–120 aa 0.470 (n = 963), 121–250 aa 0.444 (n = 504), 251 aa or more 0.414 (n = 277). If no, 16–30 aa 0.444 (n = 271), 31–60 aa 0.378 (n = 420). (Pfam truth set, raw calls, zebrafish (435 Mya) as the relative searched, setting dayhoff6, k = 9.)
3. **Can you spend about 0.458 core-hours per 1,000 proteins for each relative you search?** That is the measured mean per relative; see "Cost per 1,000 queries" below.

## Best Fmax and cost

Under the Pfam truth set, raw calls, zebrafish (435 Mya) as the relative searched, its best setting is dayhoff6, k = 9 (`dayhoff6_k9_lcFalse`): Fmax 0.539 over 2,435 true instances. Searching costs about $0.0204 per 1,000 queries (0.458 core-hours), for each relative searched.

## Known failure modes

None recorded yet.

## Where it is strong and weak

Each line compares this setting with the best setting of any other tool on the same subset of the proteins, so the other tool's setting can change from line to line. Only subsets with at least 30 true instances are compared.

Where it is closest to, or furthest ahead of, the best other tool:

- identity 60–100% to the closest same-family domain: Fmax 0.692 (n = 1,289); best other: phmmer, default options, 0.308.
- regions 61–120 aa long: Fmax 0.470 (n = 963); best other: phmmer, default options, 0.250.

Where it is furthest behind the best other tool:

- identity 20–30% to the closest same-family domain: Fmax 0.000 (n = 93); best other: phmmer, default options, 0.359.
- identity 30–40% to the closest same-family domain: Fmax 0.035 (n = 165); best other: MMseqs2, three rounds, sensitivity 7, 3 rounds, 0.209.

Swiss-Prot feature types: not run.

## Can its weak hits be trusted? {#weak-hits}

<span class="few">Not run on the dark set.</span> The weak-hit test so far covers phmmer, jackhmmer, MMseqs2 (3 rounds) and kmerseek ([how it was measured](../methods.html#weak-hits)).


## What it compares

Exact k-mer seeds in the original or reduced amino-acid alphabet, extended across mismatches. This pilot tested four settings against mouse and zebrafish, for Pfam annotations only.

## What it needs

- sequence only: yes
- 3D structure prediction: no
- GPU: no

## Reference searched

An index of the relative's proteome (Quest for Orthologs reference proteomes, release 2020_04), built once per alphabet and k-mer length.

## How to read its score

Ranks region_enrichment; corrected region-tail-probability filtering. Transfers use projected intervals, with at least 0.5 overlap. These scores do not test E-value calibration.

## Caveats of how this run was set up {#caveats}

- A feature shorter than k residues contains no complete k-mer, so it cannot be found. Figure 2 above shows how Fmax changes with region length.
- The task script records a kmerseek search that exits with an error as a search with no hits, so a crash would look like a miss. How often that happened in this run: not measured.
- Setting hp_thomas_dill2 k33 was scored, but no trace row holds its search task, so its cost is not measured, and the scoring task for it was not found either.

## Cost per 1,000 queries

Setting `dayhoff6_k9_lcFalse`, searching one relative (mean over the 2 relatives it searched): 0.458 core-hours reserved per 1,000 queries (4 cores for the task's wall time), measured on Sherlock. Peak memory 16.4 GB. That is about $0.0204 at $0.044625 per CPU-hour.
Building its databases took 0.766 core-hours over 2 databases. A database is built once and reused, so this is not in the per-query cost.

The per-query cost counts the search only. The run recorded cost per tool and setting, summed over all relatives, so the cost for one relative is the mean.

## Hardware

Hardware of the search (setting `dayhoff6_k9_lcFalse`, every task): Sherlock partition hns, from the trace. Host name: not recorded in the trace, so the node is the one SLURM's job record (sacct) gives. 15 tasks on 14 nodes. CPU: AMD 8224P (8 tasks); AMD 7742 (3 tasks); not recorded, as scontrol no longer finds the node (2 tasks); AMD 7543 (1 task); AMD 9754 (1 task). GPU: none allocated.

Hardware of the database build: Sherlock partition hns, from the trace. Host name: not recorded in the trace, so the node is the one SLURM's job record (sacct) gives. 6 tasks on 5 nodes. CPU: AMD 8224P (6 tasks). GPU: none allocated.

Sources, read 2026-10-16: the partition is the `queue` column of the run's Nextflow traces. The traces have no `hostname` column, so the node is the one SLURM's job record (`sacct`) gives for the trace's job id. CPU and GPU are that node's features in SLURM (`scontrol show node`: CPU_MNF, CPU_SKU, GPU_SKU), named as on Sherlock's [node features page](https://www.sherlock.stanford.edu/docs/advanced-topics/node-features/). Partition hns is owned by a research group, and Sherlock's [tech specs page](https://www.sherlock.stanford.edu/docs/tech/) lists no CPU models for such partitions. Script: `scripts/read_hardware.py`.

## Licence

- Licence: MIT ([source](https://github.com/seanome/kmerseek))
- Commercial use allowed: Yes.

## Settings in the table

- hp_thomas_dill2, k = 19 (`hp_thomas_dill2_k19_lcFalse`): alphabet hp_thomas_dill2 (2 letters, hydrophobic ACFILMVWY and polar DEGHKNPQRST (Thomas and Dill 1996)), k = 19, low-complexity k-mers kept
- hp_thomas_dill2, k = 30 (`hp_thomas_dill2_k30_lcFalse`): alphabet hp_thomas_dill2 (2 letters, hydrophobic ACFILMVWY and polar DEGHKNPQRST (Thomas and Dill 1996)), k = 30, low-complexity k-mers kept
- protein20, k = 5 (`protein20_k5_lcFalse`): alphabet protein20 (the 20 amino acids, not reduced), k = 5, low-complexity k-mers kept
- dayhoff6, k = 9 (`dayhoff6_k9_lcFalse`): alphabet dayhoff6 (see the kmerseek README), k = 9, low-complexity k-mers kept

## Version, container, command

- Version: kmerseek 0.6.0-rc1, Python-containing image; pilot
- Container: `docker.io/olgabot/kmerseek:0.6.0-rc1-py`

```bash
See analysis PR 239 and data/midi06-pilot/trace.tsv for the validated run.
```

998 human queries; controller 55953111; all 36 workflow tasks completed.

Tool id `kmerseek_06_pilot`. Numbers from seanome/2024-kmerseek-analysis commit `7eca428b`.

