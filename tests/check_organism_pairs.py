"""Audit every organism age against the original pair table, independently of the builder."""
import json
from pathlib import Path
import polars as pl

rows = pl.read_parquet('data/organism/timetree_pairs.parquet').drop_nulls('mya')
expected = {tuple(sorted((a,b))): age for a,b,age in rows.iter_rows() if age > 0}
benchmark = pl.read_parquet("data/results.parquet").filter(
    (pl.col("experiment") == "qfo_region_midi_plus") & (pl.col("truth_source") == "Pfam-A domain instances")
    & (pl.col("dedup_or_raw") == "raw") & (pl.col("tool") != "hmmscan"))
best = {}
for row in benchmark.filter((pl.col("stratum_axis") == "all") & (pl.col("metric") == "fmax")).sort(
        ["value", "setting"], descending=[True, False]).iter_rows(named=True):
    best.setdefault((row["target_db"], row["tool"]), row["setting"])
values = {(r["target_db"], r["stratum_axis"], r["stratum_bin"], r["tool"], r["setting"], r["metric"]): r["value"]
          for r in benchmark.iter_rows(named=True)}
ranked_pages = 0
lookups = [json.loads(line) for line in Path('data/organism/lookups.jsonl').read_text().splitlines()]
for r in lookups:
    pair = tuple(sorted((r['taxid'], r['relative']['taxid']))) if r['relative'] else None
    age = expected.get(pair)
    assert (r['mya']['value'] if r['mya'] else None) == age, r['name']
    if r['mya']:
        assert r['mya']['method'] == 'pairwise'
        assert tuple(sorted(r['mya']['between'])) == pair
    page = json.loads(Path('docs/organism',r['slug']+'.html.json').read_text())['data']
    assert page['answer']['cards']['relative']['mya'] == age, r['name']
    answer = page["answer"]
    if age is not None:
        ranked_pages += 1
        target = "QfO " + answer["stratum"]["relative"]["id"]
        band = answer["stratum"]["band"]
        axis = "all" if band == "all" else "plddt"
        candidates = []
        for (db, tool), setting in best.items():
            score = values.get((db, axis, band, tool, setting, "fmax"))
            if db == target and score is not None:
                candidates.append((score, tool, setting))
        candidates.sort(key=lambda row: (-row[0], row[1]))
        assert [(v["tool"], v["setting"]) for v in answer["verdict"]] == [(t,s) for _,t,s in candidates[:3]], r["name"]
        for v in answer["verdict"]:
            for field, metric in [("fmax","fmax"),("recall","fmax_recall"),("precision","fmax_precision"),("overlap_median","median_iou_tp")]:
                source = values[(target,axis,band,v["tool"],v["setting"],metric)]
                assert v[field] == source or (v[field] is not None and source is not None and abs(v[field]-source)<1e-9), (r["name"],field)
    if age is None:
        assert not page['answer']['verdict']
        assert page['answer']['expected_label_fraction_est'] is None
published = json.loads(Path('docs/data/organism/pairs.json').read_text())['ages']
assert published == {f'{a}:{b}': age for (a,b),age in expected.items()}
print(f'All {len(lookups)} page ages match the original species-pair table; published pair index matches exactly')

print(f"All {ranked_pages} retained rankings, settings, Fmax, recall, precision and overlap values match the source benchmark table")
