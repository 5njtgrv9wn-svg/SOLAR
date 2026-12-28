#!/usr/bin/env python3
"""Offline tests of the planar pole verification. No solver or meshes needed."""
from contextlib import redirect_stderr
import csv
import io
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'tools'))
import planar_impact as study


def synthetic(exact):
    """Synthetic cell-centred ramps with known speed and a nonzero intercept shift."""
    n = exact.case.cells
    h = study.LENGTH/n
    x = [(i+.5)*h for i in range(n)]
    frames = []
    for i in range(1, 7):
        t = i*study.END/6
        contact = study.POLE + .2*h - 172*t
        shock = study.POLE - .3*h - 991*t
        a = [exact.case.left.alpha * min(1, max(0, .5+(contact-s)/(2*h))) for s in x]
        p0 = exact.case.left.p
        p = [p0 + (exact.p-p0)*min(1, max(0, .5+(s-shock)/(2*h))) for s in x]
        frames.append((t, dict(p=p, alpha1=a, rho=[1.]*n, u=[0.]*n)))
    return frames


class PlanarImpact(unittest.TestCase):
    def test_pole_states(self):
        # Values from matching the air expansion to the Rankine-Hugoniot
        # shock relation for the stationary fill. Speeds positive towards -x.
        references = {(430, False): (176.675785, 998.586116, 139816.22),
                      (420, False): (157.778564, 984.523297, 135215.12),
                      (430, True): (183.782034, 1139.925643, 136006.84),
                      (420, True): (164.129001, 1125.329070, 131901.48)}
        self.assertCountEqual(study.MATRIX, references)
        for (speed, pure), (u, s, p) in references.items():
            spec, exact = study.problem(speed, pure, 160)
            self.assertAlmostEqual(-exact.u, u, places=5)
            self.assertAlmostEqual(-exact.left.outer, s, places=5)
            self.assertAlmostEqual(exact.p, p, places=2)
            fill = spec['initial']['regions'][0]
            self.assertEqual(fill['shape']['normal'], [1, 0, 0])
            self.assertEqual(fill['state']['alpha1'], 1. if pure else .94904)
            self.assertEqual(spec['initial']['background']['velocity'][0], exact.case.right.u)

    def test_interpolated_free_slope_and_ambiguity(self):
        _, exact = study.problem(430, False, 160)
        frames = synthetic(exact)
        row = study.measure(frames, exact)
        self.assertAlmostEqual(row['contact_m_s'], 172)
        self.assertAlmostEqual(row['refracted_m_s'], 991)
        self.assertAlmostEqual(row['fill_star_Pa'], exact.p)
        self.assertAlmostEqual(row['air_star_Pa'], exact.p)
        frames[1][1]['alpha1'][2] = 0.
        row = study.measure(frames, exact)
        self.assertEqual(row['contact_m_s'], '')
        self.assertAlmostEqual(row['refracted_m_s'], 991)
        frames[0][1]['p'] = [exact.p]*160
        self.assertEqual(study.measure(frames, exact)['refracted_m_s'], '')

    def test_exact_cell_average_profile(self):
        _, exact = study.problem(420, True, 320)
        case = exact.case
        h = study.LENGTH/case.cells
        frames = synthetic(exact)
        t, q = frames[-1]
        states = [case.recover(*exact.average(i*h, (i+1)*h, t)) for i in range(case.cells)]
        for key in q:
            q[key] = [getattr(w, 'alpha' if key == 'alpha1' else key) for w in states]
        row = study.measure(frames, exact)
        for k in study.PROFILES:
            self.assertEqual(row[k], 0.)
        q['p'][0] += 100
        q['alpha1'][0] -= .25
        row = study.measure(frames, exact)
        self.assertAlmostEqual(row['L1_p'], 100/sum(w.p for w in states))
        self.assertAlmostEqual(row['MAE_alpha'], .25/case.cells)

    def test_gates_preserve_failures(self):
        row = dict(cells=640, device='cpu', alpha_min=0., alpha_max=1., min_m1=0., min_m2=0.,
                   min_pressure=1e5, min_sound_speed_sq=1e5, repair_patches=0, first_order_steps=0,
                   peak_cfl=.4, contact_max_error_cells=1., refracted_max_error_cells=.1,
                   contact_relative_error=.01, refracted_relative_error=.003, fill_star_error=.002,
                   air_star_error=.002, balance=1e-12, analytic_totals=1e-10, transverse=0.,
                   **{k:.001 for k in study.PROFILES})
        coarse = {k:.002 for k in study.PROFILES}
        self.assertEqual(study.failures(row, coarse), [])
        row.update(contact_max_error_cells='', balance=1e-7, L1_p=.0019, first_order_steps=1)
        self.assertCountEqual(study.failures(row, coarse),
                              ['contact_max_error_cells', 'balance', 'L1_p refinement', 'time stepping'])
        row['device'] = 'gpu'
        self.assertNotIn('balance', study.failures(row, coarse))

    def test_inconsistent_history(self):
        _, exact = study.problem(430, False, 160)
        with self.assertRaisesRegex(ValueError, 'incomplete history'):
            study.balances([dict(time=0.)], dict(steps=1), exact.case)

    def test_snapshot_and_history_must_agree(self):
        q = dict(m1=[1., 0.], m2=[0., 2.], rho=[1., 2.], u=[0., -3.], E=[100., 200.])
        row = dict(mass1=.125, mass2=.25, energy=37.5, momentum_x=-.75)
        study.check_totals(q, row, .5)
        q['u'][1] = -2.9
        with self.assertRaisesRegex(ValueError, 'snapshot totals'):
            study.check_totals(q, row, .5)

    def test_read_only_and_nonzero_score(self):
        with TemporaryDirectory() as tmp, redirect_stderr(io.StringIO()):
            base = Path(tmp)/'old'
            base.mkdir()
            (base/'devices.json').write_text('["cpu"]')
            new = Path(tmp)/'new'
            with patch.object(study, 'study', return_value=[dict(passed=False, issues='balance')]) as score:
                for args in (['--out', base], ['--read', base], ['--read', base, '--results', base/'nested']):
                    with self.assertRaises(SystemExit):
                        study.main(list(map(str, args)))
                score.assert_not_called()
                args = ['--read', str(base), '--results', str(new)]
                self.assertEqual(study.main(args), 1)
                score.assert_called_once_with(base.resolve(), ['cpu'], False)
                with (new/'planar_impact.csv').open() as stream:
                    self.assertEqual(list(csv.DictReader(stream)), [dict(passed='False', issues='balance')])
                with self.assertRaises(SystemExit):
                    study.main(args)
                self.assertEqual([p.name for p in base.iterdir()], ['devices.json'])


if __name__ == '__main__':
    unittest.main()
