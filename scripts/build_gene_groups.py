#!/usr/bin/env python3
"""Recompute gene-group scores from frozen, complete December pilot calls."""
import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import polars as pl

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scorer'))
import cafa_metrics as cm
import evaluate_domain_calls as ev

GROUPS = {'immune': ('Immune genes', 'KW-0391'), 'toxin': ('Toxins', 'KW-0800')}
METRICS = ['fmax', 'fmax_precision', 'fmax_recall', 'auprc', 'median_iou_tp']


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def score(calls, truth, target_map, full_truth):
    """Keep every call on eligible proteins, including false positives and no-hit proteins."""
    if truth.is_empty():
        return None
    calls = calls.join(truth.select(pl.col('accession').alias('query_acc')).unique(),
                       on='query_acc', how='semi')
    reachable = truth.join(target_map.select('pfam_id').unique(), on='pfam_id', how='semi')
    result = cm.cafa_scalars(cm.protein_centric_curve(calls, truth, cm.information_content(full_truth)))
    result['auprc'] = ev.average_precision(ev.operating_points(calls, reachable.height, reachable=reachable))
    result['median_iou_tp'] = cm.boundary_metrics(calls, truth)['median_iou_tp']
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--check', action='store_true', help='Compare rebuilt values with frozen results without rewriting Parquet encoding')
    args = parser.parse_args()
    data = ROOT / 'data'
    folder = data / 'gene_groups'
    truth = pl.read_parquet(folder / 'pilot_truth.parquet')
    cov = pl.read_parquet(data / 'query_sets/human_midi_plus/covariates.parquet')
    old = pl.read_parquet(data / 'results.parquet')
    pilot = pl.read_parquet(data / 'midi06-pilot/metrics.parquet').filter(
        (pl.col('split') == 'all') & (pl.col('stratum_axis') == 'all'))
    members, groups = [], {}
    for group, (label, keyword) in GROUPS.items():
        annotations = pl.read_csv(folder / f'{group}.tsv', separator='\t')
        matched = cov.join(annotations, left_on='accession', right_on='Entry', how='inner')
        if matched['accession'].n_unique() != matched.height:
            raise ValueError('Duplicate accession in annotations')
        for row in matched.iter_rows(named=True):
            if keyword not in row['Keyword ID'].split('; '):
                raise ValueError('Keyword absent from returned entry')
            members.append({'accession': row['accession'], 'symbol': row['hgnc_symbol'],
                            'group': group, 'evidence': keyword})
        subset = truth.join(matched.select('accession'), on='accession', how='semi')
        groups[group] = dict(label=label, keyword=keyword, n_queries=matched.height,
                             n_eligible=subset['accession'].n_unique(), n_instances=subset.height)
    membership = pl.DataFrame(members, schema={'accession': pl.String, 'symbol': pl.String,
                                              'group': pl.String, 'evidence': pl.String})
    membership.sort('group', 'accession').write_csv(folder / 'membership.tsv', separator='\t')
    records, checks = [], []
    inputs = [folder / 'immune.tsv', folder / 'toxin.tsv', folder / 'pilot_truth.parquet', data / 'midi06-pilot/metrics.parquet',
              data / 'query_sets/human_midi_plus/covariates.parquet']
    for row in pilot.iter_rows(named=True):
        suffix = '.dedup' if row['dedup_transfers'] else ''
        path = folder / 'calls' / f"pfam.kmerseek.{row['variant']}.{row['species']}{suffix}.calls.parquet"
        calls = pl.read_parquet(path)
        map_path = data / f"query_sets/human_midi_plus/truth/pfam/maps/{row['species']}.parquet"
        target_map = pl.read_parquet(map_path)
        inputs.extend([path, map_path])
        # Refuse to publish if these inputs cannot reproduce the original full-cohort metrics.
        recomputed = score(calls, truth, target_map, truth)
        for metric in METRICS:
            if not math.isfinite(recomputed[metric]) or abs(recomputed[metric] - row[metric]) > 1e-10:
                raise ValueError(f"Full-cohort mismatch: {path.name} {metric}: {recomputed[metric]} != {row[metric]}")
        checks.append({'calls': path.name, 'metrics_reproduced': METRICS})
        template = old.filter((pl.col('tool') == 'kmerseek_06_pilot') &
            (pl.col('setting') == row['variant']) & (pl.col('target_db') == 'QfO ' + row['species']) &
            (pl.col('dedup_or_raw') == ('dedup' if row['dedup_transfers'] else 'raw')) &
            (pl.col('stratum_axis') == 'all')).row(0, named=True)
        for group in GROUPS:
            subset = truth.join(membership.filter(pl.col('group') == group).select('accession'),
                                on='accession', how='semi')
            result = score(calls, subset, target_map, truth)
            if result is None:
                continue
            for metric in METRICS:
                records.append({**template, 'stratum_axis': 'gene_group', 'stratum_bin': group,
                                'metric': metric, 'value': result[metric], 'n_instances': subset.height,
                                'source_path': 'data/gene_groups/' + path.relative_to(folder).as_posix()})
    rebuilt = pl.DataFrame(records, schema=old.schema)
    if args.check:
        from polars.testing import assert_frame_equal
        # Parquet encoding differs across platforms; compare schema, order and values.
        assert_frame_equal(rebuilt, pl.read_parquet(folder / 'results.parquet'),
                           rel_tol=0, abs_tol=1e-12)
    else:
        rebuilt.write_parquet(folder / 'results.parquet')
    sources = {}
    for group in GROUPS:
        source = json.loads((folder / f'{group}.json').read_text())
        sources[group] = {'url': source['url'], 'release': source['headers']['X-UniProt-Release'],
                          'retrieved': source['headers']['Date'], 'sha256': digest(folder / f'{group}.tsv')}
    summary = {'query_set': 'human_midi_plus', 'n_queries': cov.height, 'groups': groups,
               'sources': sources, 'checks': checks,
               'input_sha256': {str(p.relative_to(ROOT)): digest(p) for p in sorted(set(inputs))},
               'scorer_sha256': {str(p.relative_to(ROOT)): digest(p) for p in
                                 [ROOT / 'scorer/cafa_metrics.py', ROOT / 'scorer/evaluate_domain_calls.py']},
               'remote_inputs': '/scratch/users/olgabot/2024-kmerseek-analysis/nextflow-runs/qfo-pfam-region-benchmark/data/midi-plus/results-0.6-extend-pilot',
               'run_code_commit': 'b3a0b83d26734de22830f30b5429e3488a9af910',
               'scope': 'Pfam; December 2026 kmerseek pilot; mouse and zebrafish; raw and deduplicated calls',
               'membership_note': 'Reviewed UniProt keyword assignments, applied after the searches. Groups may overlap. Absence of a keyword does not establish absence of a function.'}
    (folder / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    action = 'checked' if args.check else 'wrote'
    print(json.dumps(groups))
    print(f'Reproduced {len(checks) * len(METRICS)} full-cohort values; {action} {len(records)} group values.')


if __name__ == '__main__':
    main()
