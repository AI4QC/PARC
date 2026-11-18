import importlib.util
from pathlib import Path
import unittest
import tempfile
import json
import sys

BASE=Path(__file__).resolve().parents[1]

class QueueTests(unittest.TestCase):
    def test_waiting_gate_never_launches_a_child(self):
        spec=importlib.util.spec_from_file_location('baseline_queue_wait',BASE/'supervise.py')
        q=importlib.util.module_from_spec(spec);spec.loader.exec_module(q)
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);b=root/'baselines';(b/'records').mkdir(parents=True);(root/'records').mkdir()
            (root/'records/active_training_policy.json').write_text(json.dumps(dict(max_epochs=100,phase='test100',runs=q.RUNS)))
            q.ROOT=root;q.BASE=b
            old=sys.argv;sys.argv=['supervise.py','--once']
            try:q.main()
            finally:sys.argv=old
            state=json.loads((b/'records/queue_state.json').read_text())
            self.assertEqual(state['status'],'blocked_predecessor')
            self.assertEqual(state['tasks'],{})
            self.assertFalse((b/'logs').exists())

    def test_dependencies_include_every_evaluation(self):
        spec=importlib.util.spec_from_file_location('baseline_queue',BASE/'supervise.py')
        q=importlib.util.module_from_spec(spec);spec.loader.exec_module(q)
        tasks=q.plan(BASE.parent);names=[t['name'] for t in tasks]
        self.assertEqual(len(names),len(set(names)))
        self.assertEqual(set(tasks[-1]['deps']),set(names[:-1]))
        for task in tasks:
            self.assertLessEqual(set(task['deps']),set(names))
            if task['name'].startswith('unimol_train_'):
                self.assertIn('unimol_smoke',task['deps'])
                self.assertTrue(any(x.startswith('parc_') for x in task['deps']))
        self.assertEqual(sum(t['name'].startswith('parc_') for t in tasks),6)
        self.assertEqual(sum(t['name'].startswith('unimol_eval_') for t in tasks),6)

if __name__=='__main__':unittest.main()
