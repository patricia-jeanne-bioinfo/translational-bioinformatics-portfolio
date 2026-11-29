import importlib.util
from pathlib import Path
import unittest

spec = importlib.util.spec_from_file_location('summary', Path(__file__).resolve().parents[1]/'scripts'/'02_frequency_summary.py')
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)

def row(allele, p):
    return dict(population_id='synthetic', locus='A', allele=allele, frequency=p, n_individuals=100)

class SummaryTest(unittest.TestCase):
    def test_equal(self):
        out = module.summarize([row('A*01:01',.5),row('A*02:01',.5)])[0]
        self.assertAlmostEqual(out['expected_gene_diversity'],.5)
        self.assertAlmostEqual(out['effective_alleles'],2)
    def test_incomplete_sum(self):
        with self.assertRaises(ValueError): module.summarize([row('A*01:01',.5)])
    def test_duplicate(self):
        with self.assertRaises(ValueError): module.summarize([row('A*01:01',.5),row('A*01:01',.5)])
    def test_low_resolution(self):
        with self.assertRaises(ValueError): module.summarize([row('A*01',1)])
