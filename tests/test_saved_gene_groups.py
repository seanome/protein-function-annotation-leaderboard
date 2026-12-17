"""Independent edge cases and validation gates for saved-call reuse."""
import copy
import json
import sys
import tempfile
import unittest
from pathlib import Path

import polars as pl

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from rescore_saved_gene_groups import scalars, verify_metrics, METRICS, ev
from gene_groups_page import load_baselines


class SavedGroups(unittest.TestCase):
    def test_no_hit_and_false_positive_denominators(self):
        # Two proteins, one true domain each. Only A has predictions: one right,
        # one wrong at the same threshold. Precision = 1/2, recall = (1+0)/2.
        truth = pl.DataFrame({'accession':['A','B'],'pfam_id':['F','F'],
                              'domain_start':[1,1],'domain_end':[10,10]})
        calls = pl.DataFrame({'query_acc':['A','A','OUTSIDE'], 'pfam_id':['F','BAD','F'],
            'qstart':[1,1,1], 'qend':[10,10,10], 'score':[1.,1.,1.], 'iou':[1.,0.,1.],
            'true_start':[1,None,1], 'true_end':[10,None,10],
            'is_tp':[True,False,True], 'is_gray':[False,False,False],
            'truth_is_point':[False,False,False]})
        _, cohort = ev.subset(truth,calls,'all','all','all')
        self.assertEqual(cohort.height,2)
        result = scalars(cohort,truth,truth)
        self.assertEqual(result['fmax'],.5)
        self.assertEqual(result['fmax_precision'],.5)
        self.assertEqual(result['fmax_recall'],.5)
        self.assertEqual(result['median_iou_tp'],1.)
        self.assertEqual(scalars(cohort.head(0),truth,truth)['fmax'],0.)

    def test_mismatch_and_nonfinite_fail(self):
        good = dict.fromkeys(METRICS,.5)
        verify_metrics(good,good)
        for value in [.6,float('nan'),float('inf')]:
            with self.assertRaises(ValueError):
                verify_metrics({**good,'fmax':value},good)

    def test_frozen_validation_and_mutation(self):
        source = ROOT / 'data'
        report = load_baselines(source)
        self.assertIsNotNone(report)
        self.assertEqual(len(report['validated']),142)
        self.assertEqual(report['rejected'],[])
        self.assertEqual(len(report['excluded']),2)
        self.assertEqual(len({r['tool'] for r in report['validated']}),8)
        self.assertTrue(all(r['species']!='mouse' or r['tool']!='reseek' for r in report['validated']))
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);data=root/'data';folder=data/'gene_groups';folder.mkdir(parents=True)
            (data/'query_sets').symlink_to(source/'query_sets',target_is_directory=True)
            (root/'scorer').symlink_to(ROOT/'scorer',target_is_directory=True)
            (root/'scripts').symlink_to(ROOT/'scripts',target_is_directory=True)
            (folder/'reuse_audit.json').write_bytes((source/'gene_groups/reuse_audit.json').read_bytes())
            (folder/'membership.tsv').write_bytes((source/'gene_groups/membership.tsv').read_bytes())
            changed=copy.deepcopy(report);changed['validated'][0]['reproduced']['fmax']+=.01
            (folder/'baseline_validation.json').write_text(json.dumps(changed))
            with self.assertRaisesRegex(ValueError,'Unvalidated'):
                load_baselines(data)
            incomplete=copy.deepcopy(report);incomplete['validated'].pop()
            (folder/'baseline_validation.json').write_text(json.dumps(incomplete))
            with self.assertRaisesRegex(ValueError,'Incomplete'):
                load_baselines(data)
            (folder/'baseline_validation.json').write_text(json.dumps(report))
            (folder/'membership.tsv').write_text('changed')
            with self.assertRaisesRegex(ValueError,'stale input'):
                load_baselines(data)


if __name__ == '__main__':
    unittest.main()
