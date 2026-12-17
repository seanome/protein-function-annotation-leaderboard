"""Check new metrics against raw pilot output and costs against real task timings."""
import csv,hashlib,json,sys,unittest
from pathlib import Path
import polars as pl
ROOT=Path(__file__).resolve().parents[1]
TOOL='kmerseek_06_pilot'
sys.path.insert(0,str(ROOT/'scripts'))
from build_site import load

class PilotImport(unittest.TestCase):
 def test_metrics(self):
  raw=pl.read_parquet(ROOT/'data/midi06-pilot/metrics.parquet')
  expected=raw.filter((pl.col('split')=='all')&pl.col('stratum_axis').is_in(['all','identity','feature_length_bin'])).rename({'variant':'setting','dedup_transfers':'dedup'})
  actual=load(ROOT/'data')[0].filter(pl.col('tool')==TOOL)
  keys=['truth_set','species','stratum_axis','stratum','setting','dedup']
  cols=keys+['fmax','fmax_precision','fmax_recall','auprc','median_iou_tp','n_truth_instances']
  self.assertTrue(actual.select(cols).sort(keys).equals(expected.select(cols).sort(keys)))
  self.assertEqual(actual.height,184)
  self.assertEqual(set(actual['species']),{'mouse','zebrafish'})
  self.assertEqual(set(actual['truth_set']),{'pfam'})
 def test_reserved_core_cost(self):
  comp=load(ROOT/'data')[1].filter(pl.col('tool')==TOOL)
  self.assertEqual(comp.height,8)
  row=comp.filter((pl.col('species')=='zebrafish')&(pl.col('setting')=='protein20_k5_lcFalse')).row(0,named=True)
  # Independent trace readings: 143 seconds zebrafish, 152 mouse, 4 reserved cores.
  self.assertAlmostEqual(row['cpu_h_per_1000_queries'],(143+152)*4/3600/2*1000/998)
  self.assertGreater(row['db_cpu_h'],0)
 def test_hashes(self):
  source=json.loads((ROOT/'data/SOURCE.json').read_text())
  for name,want in source['sha256'].items():self.assertEqual(hashlib.sha256((ROOT/'data'/name).read_bytes()).hexdigest(),want,name)
  for name,want in source['supplements'][0]['input_sha256'].items():self.assertEqual(hashlib.sha256((ROOT/'data/midi06-pilot'/name).read_bytes()).hexdigest(),want)
if __name__=='__main__':unittest.main()
