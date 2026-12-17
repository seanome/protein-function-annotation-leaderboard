"""Check toxin score arithmetic independently of the original pilot's aggregation."""
import copy
import json
import sys
import unittest
from pathlib import Path
import polars as pl
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from build_toxin_scores import aggregate,validate


class ToxinScores(unittest.TestCase):
    def fixture(self):
        rows=[]
        for method in ('A','B'):
            for query,tp in [('hit',2),('nohit',0)]:
                rows.append(dict(method=method,endpoint='target',reference_mode='held_out_family',query_id=query,
                    n_reference=20,n_true_positives=5,n_candidates=5 if tp else 0,
                    n_true_positives_in_candidates=2 if tp else 0,tp_at_budget=tp,
                    precision_at_budget=tp/10,recall_at_budget=tp/5,candidate_recall=2/5 if tp else 0,
                    chance_tp_at_budget=2.5,recall_at_budget_conditional=1. if tp else float('nan'),
                    hard_negative_auc=None,n_hard_negatives=0,seconds=0.1))
        return rows

    def test_known_counts_and_no_hits(self):
        rows=aggregate(pl.DataFrame(self.fixture()),10)
        self.assertEqual(len(rows),2)
        for row in rows:
            self.assertEqual(row['mean_precision_at_budget'],.1)
            self.assertEqual(row['mean_recall_at_budget'],.2)
            self.assertEqual(row['mean_candidate_recall'],.2)
            self.assertEqual(row['n_queries'],2)

    def test_invalid_duplicate_and_missing_queries(self):
        original=self.fixture()
        for value in (float('nan'),float('inf'),.99):
            rows=copy.deepcopy(original);rows[0]['precision_at_budget']=value
            with self.assertRaises(ValueError):aggregate(pl.DataFrame(rows),10)
        with self.assertRaises(ValueError):aggregate(pl.DataFrame(original+[original[0]]),10)
        with self.assertRaises(ValueError):aggregate(pl.DataFrame(original[:-1]),10)

    def test_frozen_reproduction_and_toxin_subset(self):
        report=validate(ROOT/'data/toxins')
        self.assertEqual(report,json.loads((ROOT/'data/toxins/validation.json').read_text()))
        self.assertEqual(report['n_original_values_checked'],1768)
        self.assertEqual(report['n_combinations'],136)
        data=pl.read_parquet(ROOT/'data/toxins/ranked_results.parquet')
        metadata=pl.read_csv(ROOT/'data/toxins/query_metadata.csv')
        toxin_ids=set(metadata.filter((pl.col('endpoint')=='target')&pl.col('is_toxin'))['peptide_id'])
        self.assertEqual(len(toxin_ids),100)
        picked=data.filter((pl.col('endpoint')=='target')&(pl.col('reference_mode')=='held_out_family')&
                          (pl.col('method')=='full_sequence')&pl.col('query_id').is_in(sorted(toxin_ids)))
        expected=sum(picked['tp_at_budget'])/(10*len(picked))
        row=next(r for r in report['toxin_results'] if r['endpoint']=='target' and r['reference_mode']=='held_out_family' and r['method']=='full_sequence')
        self.assertEqual(row['n_queries'],len(picked))
        self.assertAlmostEqual(row['mean_precision_at_budget'],expected)
        self.assertLess(report['max_absolute_difference'],1e-10)


if __name__=='__main__':unittest.main()
