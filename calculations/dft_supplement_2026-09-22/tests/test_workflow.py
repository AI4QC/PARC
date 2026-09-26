import importlib.util
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('workflow', ROOT / 'workflow.py')


class WorkflowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not (ROOT / 'workflow.py').exists():
            return
        cls.w = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.w)

    def api(self):
        self.assertTrue(hasattr(self, 'w'), 'workflow implementation not yet written')
        return self.w

    def test_last_energy_and_spin_after_stability_restart(self):
        w = self.api()
        out = '''SCF CONVERGED AFTER 12 CYCLES
The stability analysis shows that the wavefunction is unstable
FINAL SINGLE POINT ENERGY -100.0
SCF CONVERGED AFTER 18 CYCLES
The stability analysis shows that the wavefunction is stable
Expectation value of <S**2> : 1.03
FINAL SINGLE POINT ENERGY -100.125
ORCA TERMINATED NORMALLY'''
        r = w.parse_output(out, require_stability=True)
        self.assertTrue(r['success'])
        self.assertEqual(r['energy_hartree'], -100.125)
        self.assertEqual(r['s2'], 1.03)

    def test_unstable_final_solution_is_rejected(self):
        w = self.api()
        text = ('SCF CONVERGED AFTER 10 CYCLES\n'
                'The stability analysis shows that the wavefunction is stable\n'
                'The stability analysis shows that the wavefunction is unstable\n'
                'FINAL SINGLE POINT ENERGY -2.0\nORCA TERMINATED NORMALLY')
        self.assertFalse(w.parse_output(text, require_stability=True)['success'])

    def test_normal_termination_alone_is_insufficient(self):
        w = self.api()
        for t in ['ORCA TERMINATED NORMALLY',
                  'SCF CONVERGED AFTER 1 CYCLES\nFINAL SINGLE POINT ENERGY -1.0',
                  'FINAL SINGLE POINT ENERGY -1.0\nORCA TERMINATED NORMALLY']:
            self.assertFalse(w.parse_output(t)['success'])

    def test_nonzero_exit_rejected_even_with_good_text(self):
        w = self.api()
        t = 'SCF CONVERGED AFTER 10 CYCLES\nFINAL SINGLE POINT ENERGY -2.0\nORCA TERMINATED NORMALLY'
        self.assertFalse(w.parse_output(t, returncode=1)['success'])

    def test_missing_fod_rejected(self):
        w = self.api()
        t = 'SCF CONVERGED AFTER 10 CYCLES\nFINAL SINGLE POINT ENERGY -2.0\nORCA TERMINATED NORMALLY'
        self.assertFalse(w.parse_output(t, require_fod=True)['success'])
        self.assertTrue(w.parse_output(t + '\nN_FOD = 0.221', require_fod=True)['success'])

    def test_product_energies_are_summed(self):
        w = self.api()
        rows = [dict(reaction='rxn1', Mol=m, type=t, structure_id=m)
                for m, t in [('r', 'R'), ('ts', 'TS'), ('p0', 'P'), ('p1', 'P')]]
        energies = {'r': -10., 'ts': -9., 'p0': -6., 'p1': -5.}
        got = w.aggregate_barriers(rows, energies)[0]
        self.assertEqual(got['status'], 'complete')
        self.assertAlmostEqual(got['forward_kcal_mol'], w.HARTREE_TO_KCAL)
        self.assertAlmostEqual(got['backward_kcal_mol'], 2 * w.HARTREE_TO_KCAL)
        self.assertEqual(got['n_products'], 2)
        del energies['p1']
        got = w.aggregate_barriers(rows, energies)[0]
        self.assertEqual(got['status'], 'incomplete')
        self.assertEqual(got['backward_kcal_mol'], '')

    def test_duplicate_product_geometry_still_counts_twice(self):
        w = self.api()
        rows = [dict(reaction='rxn1', Mol=m, type=t, structure_id=s)
                for m,t,s in [('r','R','r'),('ts','TS','ts'),('p0','P','p'),('p1','P','p')]]
        got = w.aggregate_barriers(rows, {'r':-10.,'ts':-9.,'p':-5.})[0]
        self.assertAlmostEqual(got['backward_kcal_mol'], w.HARTREE_TO_KCAL)

    def test_invalid_stoichiometry_roles_rejected(self):
        w = self.api()
        rows = [dict(reaction='rxn1', Mol='p', type='P', structure_id='p')]
        self.assertEqual(w.aggregate_barriers(rows, {'p': -1.})[0]['status'], 'incomplete')


if __name__ == '__main__':
    unittest.main()
