"""Offline checks for the study readers. No prior runs or solver build required."""
import csv
import json
import math
import os
from pathlib import Path
import struct
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'solver/tools'))
import benchmark
import oil_drop
import provenance
import shock_bubble
import tubes
import validate


class StudyInputs(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory(prefix='solar-study-')
        self.addCleanup(work.cleanup)
        self.path = Path(work.name)

    def write(self, name, data):
        (self.path / name).write_text(json.dumps(data))

    def test_shear_history_needs_more_than_the_endpoint(self):
        def single(x):
            return struct.unpack('f',struct.pack('f',x))[0]
        case = json.loads((ROOT/'cases/rheology_core.json').read_text())
        T, p = case['T'], case['p_abs']
        core, oil = [provenance.api.load(key,data=provenance.DATABASE) for key in case['fluids']]
        lo, hi = .01, 1000.
        n = 1024
        step = math.log(hi/lo)/n
        knots = [single(math.log(core.mu(T,p,lo*math.exp(step*i)))) for i in range(n+1)]
        table = dict(log_mu=knots,log_g0=single(math.log(lo)),inv_dlog_g=single(1/step))
        record = dict(id=core.id,mu=core.mu(T,p,lo),rho=core.rho(T,p),mu_model='carreau_yasuda',
                      table_relative_error=.0001,shear_table=table)
        status = dict(sigma=0,fluids=[record,dict(id=oil.id,mu=oil.mu(T,p),rho=oil.rho(T,p),
                                                 mu_model=oil.models['viscosity']['model'])])
        provenance._properties(case,status,self.path)
        knots[160] += .05
        with self.assertRaisesRegex(ValueError,'knot 160'):
            provenance._properties(case,status,self.path)
        del record['shear_table']
        with self.assertRaisesRegex(ValueError,'table missing'):
            provenance._properties(case,status,self.path)

    def archive(self, case, shape, level, spacing, **extra):
        self.write('case.json', case)
        self.write('axes.json', {axis: [i*spacing for i in range(n+1)]
                                 for axis, n in zip('xyz', shape)})
        status = dict(status='complete', name=case['name'], mode=case['mode'], geometry=case['grid'],
                      device='cpu', precision='double', blocks=4, level=level, cells=math.prod(shape),
                      shape=shape, time=case['t_end'], kind='uniform', axisymmetric=case.get('axisymmetric', False),
                      transport_only=False, T=case.get('T'), p_abs=101325, warnings=[], alpha_min=0, alpha_max=1,
                      peak_divergence=0, pressure_misses=0, viscous_misses=0, initial_volume1=1, balance1=0,
                      max_abs_balance1=0, steps=1)
        status.update(extra)
        self.write('status.json', status)
        with (self.path / 'history.csv').open('w', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow('step time dt volume1 balance1 circularity rise_speed centroid_z pressure1 pressure2 max_speed'.split())
            dt = status['time'] / status['steps']
            for i in range(status['steps'] + 1):
                writer.writerow([i, i*dt, dt if i else 0, status['initial_volume1'], 0, .9, .24, 1.08, 82.2, 0, 0])
        return status

    def medium(self):
        case = json.loads((ROOT / 'cases/hysing1.json').read_text())
        case['dt_max'] = .1 / 64
        fluids = [dict(id=name, mu_model='case constant', **case['overrides'][name]) for name in case['fluids']]
        return self.archive(case, [64,1,128], 'medium', 1/64, steps=1920, sigma=24.5, fluids=fluids)

    def test_hysing_series_are_distinct(self):
        self.medium()
        self.assertEqual(benchmark.summarize(self.path, 'medium', 'hysing1')['cells'], 8192)
        for tag, field in [('fine', 'level'), ('coarse', 'level'), ('medium-half', 'dt_max'),
                           ('medium-metal', 'device')]:
            with self.subTest(tag=tag), self.assertRaisesRegex(ValueError, field):
                benchmark.summarize(self.path, tag, 'hysing1')
        with self.assertRaisesRegex(ValueError, 'name'):
            benchmark.summarize(self.path, 'medium', 'hysing2')
        # Relabelling the input alone must not pass the half-step comparison.
        case = json.loads((self.path / 'case.json').read_text())
        case['dt_max'] *= .5
        self.write('case.json', case)
        with self.assertRaisesRegex(ValueError, 'history'):
            benchmark.summarize(self.path, 'medium-half', 'hysing1')

    def test_stale_metadata_and_history(self):
        status = self.medium()
        for field, value in [('shape', [128,1,64]), ('blocks', 1), ('precision', 'single'),
                             ('status', 'failed'), ('time', 2), ('axisymmetric', True),
                             ('sigma', 1.96), ('balance1', .3)]:
            self.write('status.json', dict(status, **{field: value}))
            with self.subTest(field=field), self.assertRaises(ValueError):
                benchmark.summarize(self.path, 'medium', 'hysing1')
        self.write('status.json', status)
        axes = json.loads((self.path/'axes.json').read_text())
        axes['z'][1] *= .9
        self.write('axes.json', axes)
        with self.assertRaisesRegex(ValueError, 'z coordinates'):
            benchmark.summarize(self.path, 'medium', 'hysing1')

    def test_drop_device_and_bundled_properties(self):
        case = json.loads((ROOT/'cases/drop_roth_m50.json').read_text())
        fluids = [dict(id='roth_m50', rho=963.47, mu=.053, mu_model='constant'),
                  dict(id='water', rho=998.2065230567481, mu=.0010015672646030015, mu_model='power_sum')]
        status = self.archive(case, [64,1,128], 'medium', .004/64, fluids=fluids, sigma=.0411,
                              initial_volume1=4*math.pi*.001**3/3)
        with patch.dict(os.environ, SOLAR_FLUIDS=str(self.path/'missing')):
            self.assertTrue(oil_drop.evaluate(self.path, 'roth_m50', 64, 'cpu')['passed'])
        with self.assertRaisesRegex(ValueError, 'device'):
            oil_drop.evaluate(self.path, 'roth_m50', 64, 'gpu')
        fluids[1]['rho'] = 1000
        self.write('status.json', status)
        with self.assertRaisesRegex(ValueError, 'water.rho'):
            oil_drop.evaluate(self.path, 'roth_m50', 64, 'cpu')

    def test_compressible_device_and_order(self):
        # Reject misplaced data before any attempted field read or reference write.
        folder = self.path
        self.path = folder/'metal'
        self.path.mkdir()
        case = json.loads((ROOT/'cases/shock_bubble.json').read_text())
        self.archive(case, [650,1,89], 'coarse', .0005, blocks=2, order=2, cfl=.4)
        with self.assertRaisesRegex(ValueError, 'device'):
            shock_bubble.compare(folder, 'metal')
        self.path = folder/'contact-100-p2/run'
        self.path.mkdir(parents=True)
        case = tubes.specification('contact', 1)
        self.archive(case, [100,1,1], 'coarse', .01, blocks=2, order=1, cfl=.4)
        with self.assertRaisesRegex(ValueError, 'order'):
            tubes.compare(folder, 'contact', 100, 2)

    def test_anisotropic_box_and_line_sampling(self):
        case = json.loads((ROOT/'cases/shock_sphere.json').read_text())
        shape = [20,5,5]
        self.archive(case,shape,'coarse',.001,blocks=8,order=2,cfl=.4,
                     centerline_jk=[0,0],centerline_every=case['output']['centerline_every'],
                     fluids=[dict(id=name,source='database',gamma=g,p_inf=0.)
                             for name,g in zip(case['fluids'],(5/3,1.4))])
        widths = (.001, .0012, .0012)
        axes = {axis:[i*h for i in range(n+1)] for axis,n,h in zip('xyz',shape,widths)}
        self.write('axes.json',axes)
        def read(spacing):
            return provenance.checked_run(self.path,case,device='cpu',level='coarse',
                                          blocks=8,shape=shape,spacing=spacing)
        self.assertEqual(read(widths)['centerline_jk'],[0,0])
        for wrong in [.001, (.001,.0012,.0011), (.001,.0012), (.001,.0012,math.nan)]:
            with self.assertRaises(ValueError):
                read(wrong)
        status = read(widths)
        status['centerline_jk'] = [1,0]
        self.write('status.json',status)
        with self.assertRaisesRegex(ValueError,'centerline_jk'):
            read(widths)

    def test_validation_ignores_external_database(self):
        database = ROOT/'fluids/data'
        self.assertEqual(provenance.SOLAR[1:], ('--database', database))
        args = ['validate.py', '--out', str(self.path/'validation'), '--only', 'dambreak']
        with patch.dict(os.environ, SOLAR_FLUIDS=str(self.path/'missing')), patch.object(sys, 'argv', args), \
                patch.object(validate.subprocess, 'run', side_effect=StopIteration) as launch, \
                patch('builtins.print'), self.assertRaises(StopIteration):
            validate.main()
        self.assertEqual(launch.call_args.kwargs['env']['SOLAR_FLUIDS'], str(database))


if __name__ == '__main__':
    unittest.main()
