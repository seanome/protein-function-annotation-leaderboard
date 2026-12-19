#!/usr/bin/env python3
"""Validate and aggregate saved per-query venom retrieval scores. Never run retrieval."""
import argparse
import csv
import hashlib
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path

import polars as pl

ROOT = Path(__file__).resolve().parents[1]
KEYS = ('method', 'endpoint', 'reference_mode')
MEANS = {'mean_candidate_recall': 'candidate_recall',
         'mean_precision_at_budget': 'precision_at_budget',
         'mean_recall_at_budget': 'recall_at_budget',
         'mean_recall_at_budget_conditional': 'recall_at_budget_conditional',
         'mean_tp_at_budget': 'tp_at_budget',
         'mean_chance_tp_at_budget': 'chance_tp_at_budget',
         'mean_hard_negative_auc': 'hard_negative_auc', 'seconds_per_query': 'seconds'}


def close(a, b, label):
    if a is None or b is None:
        if a != b:
            raise ValueError(f'Missing value mismatch: {label}')
    elif not math.isfinite(a) or not math.isfinite(b) or abs(a-b) > 1e-10:
        raise ValueError(f'Value mismatch: {label}: {a} != {b}')


def aggregate(frame, budget):
    groups = defaultdict(list)
    seen = set()
    cohorts = {}
    for row in frame.to_dicts():
        key = tuple(row[k] for k in KEYS)
        identity = (*key, row['query_id'])
        if identity in seen:
            raise ValueError('Duplicate method/query record')
        seen.add(identity)
        n, tp, cand, ctp = (row[k] for k in ('n_true_positives','tp_at_budget','n_candidates','n_true_positives_in_candidates'))
        ref = row['n_reference']
        if not 0 < n <= ref or not 0 <= tp <= min(budget, ctp) or not 0 <= ctp <= min(n, cand) or not 0 <= cand <= ref:
            raise ValueError('Invalid query counts')
        for column, wanted in {'precision_at_budget':tp/budget, 'recall_at_budget':tp/n,
                              'candidate_recall':ctp/n, 'chance_tp_at_budget':budget*n/ref}.items():
            close(row[column], wanted, column)
        conditional = row['recall_at_budget_conditional']
        if ctp:
            close(conditional, tp/ctp, 'conditional recall')
        elif conditional is not None and not math.isnan(conditional):
            raise ValueError('Conditional recall must be missing with no candidate positives')
        groups[key].append(row)
    for key, rows in groups.items():
        ids = {r['query_id'] for r in rows}
        cohort_key = key[1:]
        if cohort_key in cohorts and ids != cohorts[cohort_key]:
            raise ValueError('Methods have different query cohorts')
        cohorts[cohort_key] = ids
    output = []
    for key, rows in sorted(groups.items()):
        result = dict(zip(KEYS, key))
        result['n_queries'] = len(rows)
        for name, column in MEANS.items():
            values = [r[column] for r in rows if r[column] is not None and not math.isnan(r[column])]
            result[name] = math.fsum(values)/len(values) if values else None
        result.update(n_queries_with_a_candidate_true_positive=sum(r['n_true_positives_in_candidates']>0 for r in rows),
                      n_queries_with_hard_negatives=sum(r['n_hard_negatives']>0 for r in rows),
                      median_candidates=statistics.median(r['n_candidates'] for r in rows),
                      total_seconds=math.fsum(r['seconds'] for r in rows))
        output.append(result)
    return output


def validate(folder):
    provenance = json.loads((folder/'source.json').read_text())
    for name, expected in provenance['input_sha256'].items():
        if hashlib.sha256((folder/name).read_bytes()).hexdigest() != expected:
            raise ValueError(f'Changed frozen input: {name}')
    config = json.loads((folder/'config.used.json').read_text())
    if config['budget'] != provenance['budget']:
        raise ValueError('Review budget differs')
    frame = pl.read_parquet(folder/'ranked_results.parquet')
    rows = aggregate(frame, config['budget'])
    with (folder/'summary.csv').open() as handle:
        original = {tuple(r[k] for k in KEYS):r for r in csv.DictReader(handle)}
    if set(original) != {tuple(r[k] for k in KEYS) for r in rows}:
        raise ValueError('Incomplete original summary')
    comparisons, max_difference = 0, 0.
    for row in rows:
        old = original[tuple(row[k] for k in KEYS)]
        for column, value in row.items():
            if column in KEYS:
                continue
            expected = float(old[column]) if old[column] else None
            close(value, expected, column)
            if value is not None:
                max_difference = max(max_difference, abs(value-expected))
            comparisons += 1
    metadata = pl.read_csv(folder/'query_metadata.csv')
    if metadata.select('peptide_id','endpoint').is_duplicated().any():
        raise ValueError('Duplicate query metadata')
    unmatched = frame.join(metadata, left_on=['query_id','endpoint'], right_on=['peptide_id','endpoint'], how='anti')
    if unmatched.height:
        raise ValueError('Missing query metadata')
    toxins = frame.join(metadata.filter(pl.col('is_toxin')), left_on=['query_id','endpoint'],
                        right_on=['peptide_id','endpoint'], how='semi')
    toxin_results = aggregate(toxins, config['budget'])
    cohorts = []
    for endpoint in sorted(metadata['endpoint'].unique()):
        requested = metadata.filter((pl.col('endpoint')==endpoint) & pl.col('is_toxin'))
        for mode in config['reference_modes']:
            scored = toxins.filter((pl.col('endpoint')==endpoint)&(pl.col('reference_mode')==mode))['query_id'].n_unique()
            cohorts.append(dict(endpoint=endpoint,reference_mode=mode,n_requested=requested.height,
                                n_scored=scored,n_without_positive=requested.height-scored,
                                sources=requested.group_by('source').len().sort('source').to_dicts()))
    return {'provenance':provenance, 'toxin_results':toxin_results, 'toxin_cohorts':cohorts, 'n_per_query_rows':frame.height, 'n_combinations':len(rows),
            'n_original_values_checked':comparisons, 'max_absolute_difference':max_difference,
            'budget':config['budget'], 'results':rows}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--data',type=Path,default=ROOT/'data/toxins')
    parser.add_argument('--out',type=Path,default=ROOT/'data/toxins/validation.json')
    args=parser.parse_args()
    result=validate(args.data)
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(f"Validated {result['n_per_query_rows']} per-query rows; reproduced {result['n_original_values_checked']} original values across {result['n_combinations']} combinations.")


if __name__=='__main__':
    main()
