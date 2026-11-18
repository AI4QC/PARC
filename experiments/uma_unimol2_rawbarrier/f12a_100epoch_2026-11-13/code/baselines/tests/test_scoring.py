import importlib.util
from pathlib import Path
import unittest

BASE=Path(__file__).resolve().parents[1]

class ScoringTests(unittest.TestCase):
    def score(self):
        self.assertTrue((BASE/'score.py').exists(),'score adapter not implemented')
        spec=importlib.util.spec_from_file_location('baseline_score',BASE/'score.py')
        m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
    def test_error_columns_are_not_predictions(self):
        m=self.score()
        self.assertEqual(m.prediction_from_error('50','-3'),47)
    def test_ranking_excludes_reference_ties_and_counts_predicted_ties(self):
        m=self.score()
        rows=[dict(reaction='a',ref=1,pred=2,group='g'),dict(reaction='b',ref=4,pred=2,group='g'),dict(reaction='c',ref=4,pred=1,group='g')]
        stat=m.selectivity(rows)
        self.assertEqual(stat['pair_all_N'],2)
        self.assertEqual(stat['pair_all_accuracy'],0)
        self.assertEqual(stat['top1_accuracy'],0)

if __name__=='__main__':unittest.main()
