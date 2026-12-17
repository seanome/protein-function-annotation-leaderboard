#!/usr/bin/env python3
"""Validate saved Pfam calls and rescore immune proteins, without running searches.

Run on Sherlock with the repository's frozen truth, maps and scorer. Only aggregate
scores and validation metadata leave the cluster. Failed task attempts are excluded.
"""
import argparse
import hashlib
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
import polars as pl

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scorer'))
import cafa_metrics as cm
import evaluate_domain_calls as ev

METRICS = ('fmax', 'fmax_precision', 'fmax_recall', 'auprc', 'median_iou_tp')
KEY = ['query_acc', 'pfam_id', 'true_start', 'true_end']


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def scalars(calls, truth, target_map):
    """Use the pinned scorer; compute only its median-IoU component for boundaries."""
    reachable = truth.join(target_map.select('pfam_id').unique(), on='pfam_id', how='semi')
    out = cm.cafa_scalars(cm.protein_centric_curve(calls, truth, cm.information_content(truth)))
    out['auprc'] = ev.average_precision(ev.operating_points(calls, reachable.height, reachable=reachable))
    tp = calls.filter(pl.col('is_tp') & ~pl.col('truth_is_point').fill_null(False))
    out['median_iou_tp'] = float(tp['iou'].median()) if tp.height else 0.0
    return {name: out[name] for name in METRICS}


def verify_metrics(actual, expected, tolerance=1e-10):
    for name in METRICS:
        a, b = actual[name], expected[name]
        if not math.isfinite(a) or b is None or not math.isfinite(b) or abs(a - b) > tolerance:
            raise ValueError(f'{name}: recomputed {a}, saved {b}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--remote-root', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--sample', action='store_true')
    args = parser.parse_args()
    folder = ROOT / 'data/gene_groups'
    audit = json.loads((folder / 'reuse_audit.json').read_text())
    truth_path = ROOT / 'data/query_sets/human_midi_plus/truth/pfam/human_truth.parquet'
    truth = pl.read_parquet(truth_path)
    members = pl.read_csv(folder / 'membership.tsv', separator='\t').filter(pl.col('group') == 'immune')
    immune = truth.join(members.select('accession'), on='accession', how='semi')
    assert truth.height == 2435 and truth['accession'].n_unique() == 998
    assert immune.height == 217 and immune['accession'].n_unique() == 89
    result = {'query_set': 'human_midi_plus', 'truth_source': 'pfam', 'group': 'immune',
              'n_queries': 998, 'n_group_queries': 89, 'n_group_instances': 217,
              'slurm_job_id': os.environ.get('SLURM_JOB_ID'),
              'versions': {'python': sys.version.split()[0], 'polars': pl.__version__, 'numpy': np.__version__},
              'scorer_sha256': {n: sha256(ROOT / 'scorer' / n) for n in ['cafa_metrics.py','evaluate_domain_calls.py']},
              'truth_sha256': sha256(truth_path), 'membership_sha256': sha256(folder / 'membership.tsv'),
              'script_sha256': sha256(__file__), 'validated': [], 'rejected': [], 'excluded': []}
    args.out.mkdir(parents=True, exist_ok=True)
    tasks = sorted(audit['tasks'], key=lambda t: ('reseek' in t['tag'], t['tag']))
    if args.sample:
        tasks = [t for t in tasks if t['tag'].startswith('zebrafish / mmseqs2_seqseq')]
    seen = set()
    for task in tasks:
        if task['status'] != 'COMPLETED' or task['exit'] != '0':
            result['excluded'].append({'task': task['tag'], 'hash': task['hash'], 'reason': 'Task did not complete successfully'})
            continue
        for f in sorted(task['files'], key=lambda x: x['path']):
            path = args.remote_root / f['path']
            record = {'path': f['path'], 'task_hash': task['hash']}
            try:
                if path.stat().st_size != f['bytes']:
                    raise ValueError('Call file size changed since audit')
                metric_path = Path(str(path).replace('.calls.parquet','.metrics.parquet'))
                saved = pl.read_parquet(metric_path).filter((pl.col('split') == 'all') & (pl.col('stratum_axis') == 'all'))
                if saved.height != 1:
                    raise ValueError(f'Expected one full-cohort metric row, got {saved.height}')
                row = saved.row(0, named=True)
                identity = (row['tool'], row['variant'], row['species'], row['dedup_transfers'])
                if identity in seen:
                    raise ValueError('Duplicate method/setting/species/call mode')
                seen.add(identity)
                record.update(tool=row['tool'], setting=row['variant'], species=row['species'],
                              dedup_or_raw='dedup' if row['dedup_transfers'] else 'raw',
                              transfer_mode=row.get('transfer_mode'), interval_semantics=row['interval_semantics'])
                if row.get('transfer_mode') != 'projected' or row['min_overlap'] != 0.5:
                    raise ValueError('Incompatible domain-transfer or overlap rule')
                calls = pl.read_parquet(path)
                n_file_calls = calls.height
                # The saved calls precede the evaluator's cohort selection. Apply its
                # original all-proteins subset before comparing saved metric counts.
                _, calls = ev.subset(truth, calls, 'all', 'all', 'all')
                record['n_file_calls'] = n_file_calls
                record['n_outside_cohort'] = n_file_calls - calls.height
                if calls.height != row['n_calls'] or truth.height != row['n_truth_instances'] or truth['accession'].n_unique() != row['n_stratum_proteins']:
                    raise ValueError('Saved call or truth counts do not match')
                if calls.filter(~pl.col('query_acc').is_in(truth['accession'].implode())).height:
                    raise ValueError('Calls contain queries outside the frozen cohort')
                # A matched instance must exist in the frozen truth, even for gray calls.
                matched = calls.filter(pl.col('true_start').is_not_null()).select(KEY).unique()
                keys = truth.select(pl.col('accession').alias('query_acc'), 'pfam_id',
                                    pl.col('domain_start').cast(pl.Int64).alias('true_start'),
                                    pl.col('domain_end').cast(pl.Int64).alias('true_end'))
                if matched.join(keys, on=KEY, how='anti').height:
                    raise ValueError('Matched domain instances absent from frozen truth')
                map_path = ROOT / f'data/query_sets/human_midi_plus/truth/pfam/maps/{row["species"]}.parquet'
                target_map = pl.read_parquet(map_path)
                reachable = truth.join(target_map.select('pfam_id').unique(), on='pfam_id', how='semi')
                if reachable.height != row['n_reachable_instances']:
                    raise ValueError('Reference-family denominator does not match')
                full = scalars(calls, truth, target_map)
                verify_metrics(full, row)
                group_calls = calls.join(members.select(pl.col('accession').alias('query_acc')), on='query_acc', how='semi')
                group_scores = scalars(group_calls, immune, target_map)
                if any(not math.isfinite(v) or not 0 <= v <= 1 for v in group_scores.values()):
                    raise ValueError('Invalid immune metric')
                record.update(calls_sha256=sha256(path), metrics_sha256=sha256(metric_path), map_sha256=sha256(map_path),
                              n_calls=calls.height, n_group_calls=group_calls.height,
                              n_group_with_calls=group_calls['query_acc'].n_unique(),
                              n_group_reachable=immune.join(target_map.select('pfam_id').unique(),on='pfam_id',how='semi').height,
                              original={n: row[n] for n in METRICS}, reproduced=full, immune=group_scores)
                result['validated'].append(record)
                print('PASS', path.name, group_scores, flush=True)
            except Exception as exc:
                record['reason'] = str(exc)
                result['rejected'].append(record)
                print('REJECT', path.name, str(exc), flush=True)
            (args.out / 'validation.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print('Validated',len(result['validated']),'rejected',len(result['rejected']),'excluded tasks',len(result['excluded']),flush=True)
    if not result['validated']:
        raise SystemExit('No result passed validation')


if __name__ == '__main__':
    main()
