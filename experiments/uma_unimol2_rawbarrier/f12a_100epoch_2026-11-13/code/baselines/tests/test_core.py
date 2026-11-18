import importlib.util
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest

BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE))

class CoreTests(unittest.TestCase):
    def core(self):
        self.assertTrue((BASE/'core.py').exists(), 'baseline core not implemented')
        import core
        return core

    def test_references_sum_all_product_fragments(self):
        c=self.core()
        rows=[dict(Mol=m,reaction='rxn000001',type=t,ref_kcal_mol=e,split='train')
              for m,t,e in [('r','R',-100),('ts','TS',-90),('p1','P',-60),('p2','P',-45)]]
        ref=c.references(rows)['rxn000001']
        self.assertEqual((ref['forward'],ref['backward'],ref['reaction_energy']),(10,15,-5))
        with self.assertRaises(ValueError):c.references(rows+[rows[0]])
        with self.assertRaises(ValueError):c.references(rows[:2])

    def test_id_join_is_order_independent_and_refuses_missing(self):
        c=self.core()
        rows=[dict(reaction='b',pred_forward=4),dict(reaction='a',pred_forward=2)]
        self.assertEqual(c.align(rows,['a','b'],'pred_forward'),[2,4])
        for invalid in [rows+rows[:1],rows[:1],[dict(reaction='a',pred_forward=float('nan'))]]:
            with self.assertRaises(ValueError):c.align(invalid,['a','b'],'pred_forward')

    def test_all_six_must_succeed_not_just_exit(self):
        c=self.core()
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);phase='extend100_fixture'
            (root/'records').mkdir()
            (root/'records/active_training_policy.json').write_text(json.dumps(dict(phase=phase,max_epochs=100,runs=c.RUNS)))
            for run in c.RUNS:
                p=root/'runs'/run/phase;p.mkdir(parents=True)
                ck=p/'checkpoints/final';ck.mkdir(parents=True)
                (ck/'COMPLETE').touch();(ck/'.metadata').touch()
                (ck/'state.json').write_text(json.dumps({'progress':{'num_epochs_completed':100}}))
                (p/'FINISHED.json').write_text('{}')
                (p/'COMPLETION_REASON.json').write_text(json.dumps(dict(reason='max_epochs_or_requested_limit',max_epochs=100,progress={'num_epochs_completed':100})))
                (p.parent/'selected_barrier_checkpoint.json').write_text(json.dumps(dict(best_checkpoint=str(ck))))
                (root/'records'/f'{run}.exit.json').write_text(json.dumps(dict(returncode=0,config=str(root/'configs'/f'{run}_{phase}.yaml'))))
            self.assertEqual(c.gate(root,lambda r:False)['status'],'ready')
            self.assertEqual(c.gate(root,lambda r:r=='random')['status'],'waiting')
            (root/'records/fold2.exit.json').write_text(json.dumps(dict(returncode=1)))
            self.assertEqual(c.gate(root,lambda r:False)['status'],'blocked')

    def test_early_stop_requires_complete_marker(self):
        c=self.core()
        with self.assertRaises(ValueError):c.metrics([float('inf')],[1])
        self.assertAlmostEqual(c.metrics([1,3],[2,1])['MAE'],1.5)

    def test_metrics_include_tail_errors_and_r2(self):
        c=self.core();m=c.metrics([1.,4.],[1.,2.])
        self.assertIn('P95AE',m)
        self.assertAlmostEqual(m['P95AE'],1.9)
        self.assertEqual(m['R2'],-7.)
        self.assertEqual(m['FractionWithin2'],1.)

    def test_scheduler_and_patience_resume(self):
        c=self.core();s=c.EarlyStop(20,.001)
        self.assertTrue(s.observe(1,1)['best'])
        s.observe(.9995,2)
        resumed=c.EarlyStop.from_dict(s.state)
        self.assertFalse(resumed.observe(.9995,20)['stop'])
        self.assertTrue(resumed.observe(.9995,21)['stop'])
        self.assertGreater(c.learning_rate(1,1000),0)
        self.assertEqual(c.learning_rate(1000,1000),1e-6)

if __name__=='__main__':unittest.main()
