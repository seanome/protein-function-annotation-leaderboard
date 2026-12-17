#!/usr/bin/env python3
"""Append the validated December pilot to the published long-format tables."""
import collections
import csv
import hashlib
import json
import re
from pathlib import Path
import polars as pl

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'
INPUT=DATA/'midi06-pilot'
TOOL='kmerseek_06_pilot'
EXP='qfo_region_midi_plus'
COMMIT='b3a0b83d26734de22830f30b5429e3488a9af910'
METRICS=['fmax','fmax_precision','fmax_recall','auprc','median_iou_tp']

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def seconds(s):
    parts=re.findall(r'([\d.]+)(ms|d|h|m|s)',s)
    if not parts:raise ValueError(s)
    return sum(float(n)*{'d':86400,'h':3600,'m':60,'s':1,'ms':.001}[u] for n,u in parts)

def main():
    old=pl.read_parquet(DATA/'results.parquet').filter(pl.col('tool')!=TOOL)
    comp=pl.read_parquet(DATA/'compute.parquet').filter(pl.col('tool')!=TOOL)
    baseline=old.filter(pl.col('experiment')==EXP)
    raw=pl.read_parquet(INPUT/'metrics.parquet')
    use=raw.filter((pl.col('split')=='all')&pl.col('stratum_axis').is_in(['all','identity','feature_length_bin']))
    assert use.height==184 and set(use['truth_set'])=={'pfam'}
    assert set(use['transfer_mode'])=={'projected'} and set(use['min_overlap'])=={.5}
    assert set(use['species'])=={'mouse','zebrafish'}
    assert set(use.filter(pl.col('stratum_axis')=='all')['n_truth_instances'])=={2435}
    records=[]
    for r in use.iter_rows(named=True):
        reference=baseline.filter((pl.col('target_db')=='QfO '+r['species'])&(pl.col('truth_source')=='Pfam-A domain instances'))
        assert reference.height
        example=reference.row(0,named=True)
        check=reference.filter((pl.col('stratum_axis')==r['stratum_axis'])&(pl.col('stratum_bin')==r['stratum']))
        if check.height:assert set(check['n_instances'])=={r['n_truth_instances']}
        for metric in METRICS:
            records.append(dict(experiment=EXP,tool=TOOL,tool_version='0.6.0-rc1-py',setting=r['variant'],query_set=example['query_set'],target_db=example['target_db'],target_db_version=example['target_db_version'],target_mya_to_human=example['target_mya_to_human'],stratum_axis=r['stratum_axis'],stratum_bin=r['stratum'],metric=metric,value=r[metric],n_instances=r['n_truth_instances'],truth_source='Pfam-A domain instances',truth_version=example['truth_version'],dedup_or_raw='dedup' if r['dedup_transfers'] else 'raw',source_path='data/midi06-pilot/metrics.parquet',source_commit=COMMIT))
    new=pl.DataFrame(records,schema=old.schema)
    assert not new.drop('value').is_duplicated().any()
    grouped=collections.defaultdict(list)
    for r in csv.DictReader((INPUT/'trace.tsv').open(),delimiter='\t'):
        if r['process'] not in ['kmerseekSearch','kmerseekIndex']:continue
        assert r['status']=='COMPLETED' and r['exit']=='0'
        species,setting=r['tag'].split('_',1)
        grouped[(setting.replace('lcfalse','lcFalse'),r['process'])].append((species,r))
    assert len(grouped)==8
    costs=[]
    for (setting,process),rs in grouped.items():
        assert len(rs)==2 and {sp for sp,r in rs}=={'mouse','zebrafish'}
        assert {int(r['cpus']) for sp,r in rs}=={4}
        wall=sum(seconds(r['realtime']) for sp,r in rs)
        ram=[]
        for sp,r in rs:
            n,u=r['peak_rss'].split();ram.append(float(n)*{'GB':1,'MB':1/1024,'KB':1/1024**2}[u])
        costs.append(dict(experiment=EXP,tool=TOOL,setting=setting,step=process,n_tasks=2,n_target_dbs=2,wall_s=wall,cores=4,cpu_h=wall*4/3600,peak_ram_gb=max(ram),gpu_type='none',gpu_h=0.,n_queries=998,n_targets=None,source='data/midi06-pilot/trace.tsv'))
    nc=pl.DataFrame(costs,schema=comp.schema)
    pl.concat([old,new]).write_parquet(DATA/'results.parquet')
    pl.concat([comp,nc]).write_parquet(DATA/'compute.parquet')
    src=json.loads((DATA/'SOURCE.json').read_text())
    src['supplements']=[dict(tool=TOOL,repo='seanome/2024-kmerseek-analysis',commit=COMMIT,run_date='2026-12-15',controller='55953111',scope='Pfam only; 998 human queries; mouse and zebrafish; four extended settings',cost_convention='Reserved core-hours averaged over the two searched targets, as on the published site. Database build recorded separately.',input_sha256={f:digest(INPUT/f) for f in ['metrics.parquet','trace.tsv']})]
    prov=json.loads((DATA/'provenance.json').read_text());prov['supplements']=src['supplements']
    for f in ['results.parquet','compute.parquet']:
        if f in prov.get('outputs',{}):prov['outputs'][f]=digest(DATA/f)
    (DATA/'provenance.json').write_text(json.dumps(prov,indent=1)+'\n')
    for f in ['results.parquet','compute.parquet','provenance.json']:src['sha256'][f]=digest(DATA/f)
    (DATA/'SOURCE.json').write_text(json.dumps(src,indent=1)+'\n')
    print(f'Added {new.height} long metric rows and {nc.height} search/build rows; retained {old.height} historical metric rows.')

if __name__=='__main__':main()
