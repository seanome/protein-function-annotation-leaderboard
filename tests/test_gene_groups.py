"""Check complete-result reuse and failure cases for gene-group scoring."""
import json
import sys
import unittest
from pathlib import Path
import polars as pl

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from build_gene_groups import score, digest


class GeneGroups(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.folder = ROOT / 'data/gene_groups'
        cls.truth = pl.read_parquet(cls.folder / 'pilot_truth.parquet')
        cls.calls = pl.read_parquet(cls.folder / 'calls/pfam.kmerseek.protein20_k5_lcFalse.zebrafish.calls.parquet')
        cls.target = pl.read_parquet(ROOT / 'data/query_sets/human_midi_plus/truth/pfam/maps/zebrafish.parquet')

    def test_empty_is_missing_not_zero(self):
        self.assertIsNone(score(self.calls, self.truth.head(0), self.target, self.truth))

    def test_no_hits_is_zero(self):
        result = score(self.calls.head(0), self.truth, self.target, self.truth)
        self.assertEqual(result['fmax'], 0)
        self.assertEqual(result['auprc'], 0)

    def test_false_positives_are_retained(self):
        protein = self.truth['accession'][0]
        truth = self.truth.filter(pl.col('accession') == protein)
        good = truth.select(pl.col('accession').alias('query_acc'), 'pfam_id',
                            pl.col('domain_start').cast(pl.Int64).alias('qstart'),
                            pl.col('domain_end').cast(pl.Int64).alias('qend'),
                            pl.col('domain_start').cast(pl.Int64).alias('true_start'),
                            pl.col('domain_end').cast(pl.Int64).alias('true_end')).with_columns(
            pl.lit(1.).alias('score'), pl.lit(True).alias('is_tp'), pl.lit(False).alias('is_gray'),
            pl.lit(1.).alias('iou'))
        bad = good.head(1).with_columns(pl.lit('WRONG_FAMILY').alias('pfam_id'),
            pl.lit(False).alias('is_tp'), pl.lit(None,dtype=pl.Int64).alias('true_start'),
            pl.lit(None,dtype=pl.Int64).alias('true_end'), pl.lit(0.).alias('iou'))
        clean = score(good, truth, self.target, self.truth)
        dirty = score(pl.concat([good,bad]), truth, self.target, self.truth)
        self.assertEqual(clean['fmax'], 1.)
        self.assertLess(dirty['fmax'], clean['fmax'])
        self.assertGreater(dirty['fmax'], 0.)

    def test_inputs_and_membership(self):
        summary = json.loads((self.folder / 'summary.json').read_text())
        for path, expected in {**summary['input_sha256'], **summary['scorer_sha256']}.items():
            self.assertEqual(digest(ROOT / path), expected, path)
        members = pl.read_csv(self.folder / 'membership.tsv', separator='\t')
        annotations = pl.read_csv(self.folder / 'immune.tsv', separator='\t')
        queries = pl.read_parquet(ROOT / 'data/query_sets/human_midi_plus/covariates.parquet')
        expected = set(queries['accession']) & set(annotations['Entry'])
        self.assertEqual(set(members['accession']), expected)
        self.assertEqual(len(expected), 89)
        self.assertEqual(summary['groups']['toxin']['n_queries'], 0)
        results = pl.read_parquet(self.folder / 'results.parquet')
        self.assertEqual(results.height, 80)
        self.assertEqual(set(results['stratum_bin']), {'immune'})
        self.assertEqual(set(results['n_instances']), {217})
        keys = ['tool','setting','target_db','truth_source','dedup_or_raw','stratum_axis','stratum_bin','metric']
        self.assertFalse(results.select(keys).is_duplicated().any())


if __name__ == '__main__':
    unittest.main()
