"""Execution-control tests. The fixture executable is not a chemistry engine."""
import contextlib
import csv
import importlib.util
import io
import json
import os
from pathlib import Path
import shutil
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

PACKAGE = Path(__file__).resolve().parents[1]


class ExecutionTests(unittest.TestCase):
    def setUp(self):
        spec = importlib.util.spec_from_file_location('workflow_test', PACKAGE/'workflow.py')
        self.w = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.w)
        self.temp = tempfile.TemporaryDirectory(prefix='rrdb7 execution ')
        self.root = Path(self.temp.name)
        self.w.ROOT = self.root
        jobs = self.w.read_csv(PACKAGE/'manifests/jobs.csv')
        self.selected = [next(j for j in jobs if j['batch']==b) for b in ('d2','force')]
        self.w.write_csv(self.root/'manifests/jobs.csv',self.selected)
        for job in self.selected:
            for key in ('xyz','input'):
                dest = self.root/job[key]; dest.parent.mkdir(parents=True,exist_ok=True)
                shutil.copyfile(PACKAGE/job[key],dest)
        bindir = self.root/'bin'; bindir.mkdir()
        self.binary = bindir/'orca'
        self.binary.write_text('''#!/usr/bin/env python3
from pathlib import Path
text = Path('job.inp').read_text()
print('Program Version 6.0.0')
print('SCF CONVERGED AFTER 12 CYCLES')
print('The stability analysis shows that the wavefunction is stable')
print('Expectation value of <S**2> : 0.125')
print('FINAL SINGLE POINT ENERGY -20.250')
print('ORCA TERMINATED NORMALLY')
if 'EnGrad' in text:
    n = len([x for x in text.split('* xyz 0 1')[1].split('*')[0].splitlines() if x.strip()])
    Path('job.engrad').write_text(str(n)+'\\n-20.25\\n'+'0.001\\n'*(3*n)+'1 0 0 0\\n'*n)
''')
        self.binary.chmod(0o755)
        for name in ('orca_scf','mpirun'):
            p = bindir/name; p.write_text('#!/bin/sh\nexit 0\n'); p.chmod(0o755)
        conf = json.loads((PACKAGE/'server.json').read_text())
        conf['orca'] = str(self.binary)
        (self.root/'server.json').write_text(json.dumps(conf))
        self.env = patch.dict(os.environ,{'PATH':str(bindir)+os.pathsep+os.environ['PATH']})
        self.env.start()

    def tearDown(self):
        self.env.stop()
        self.temp.cleanup()

    def run_one(self, index=0):
        tasklist = self.root/'tasks.csv'
        self.w.write_csv(tasklist,[{'job_id':j['job_id']} for j in self.selected])
        with contextlib.redirect_stdout(io.StringIO()):
            self.w.run_job(SimpleNamespace(list=str(tasklist),index=index,config=None))

    def test_relocation_success_skip_and_tamper_retry(self):
        self.run_one()
        job = self.selected[0]
        first = self.w.load_status(job)
        self.assertTrue(first['success'])
        self.assertEqual(first['energy_hartree'],-20.25)
        self.run_one()
        self.assertEqual(self.w.load_status(job)['output'], first['output'])
        (self.root/first['output']).write_text('truncated')
        self.assertFalse(self.w.load_status(job)['success'])
        self.run_one()
        second = self.w.load_status(job)
        self.assertTrue(second['success'])
        self.assertNotEqual(second['output'],first['output'])
        self.assertTrue((self.root/first['output']).exists())

    def test_gradient_artifact_is_required_during_collection(self):
        self.run_one(1)
        job = self.selected[1]
        first = self.w.load_status(job)
        self.assertTrue(first['success'])
        (self.root/first['output']).with_name('job.engrad').write_text('corrupted')
        self.assertFalse(self.w.load_status(job)['success'])

    def test_failed_launch_has_retriable_status(self):
        self.binary.write_text('#!/bin/sh\nexit 7\n')
        with self.assertRaises(RuntimeError):
            self.run_one()
        status = self.w.load_status(self.selected[0])
        self.assertFalse(status['success'])
        self.assertEqual(status['returncode'],7)

    def test_sbatch_array_and_argument_boundaries(self):
        conf = self.w.config()
        cmd = self.w.sbatch_command(conf,500,self.root/'a b.csv',self.root/'cfg.json','123')
        self.assertIn('--array=0-499%8',cmd)
        self.assertIn('--dependency=afterany:123',cmd)
        self.assertIn(str(self.root/'a b.csv'),cmd)
        self.assertEqual(cmd.count('--cpus-per-task=1'),1)


if __name__ == '__main__':
    unittest.main()
