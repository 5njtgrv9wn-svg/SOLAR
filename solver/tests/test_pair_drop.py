#!/usr/bin/env python3
"""Synthetic capillary histories and in-memory archives. No solver or mesh tools required."""
import contextlib
import csv
import io
import json
import math
import os
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
import pair_drop as study


AXES = {d:[i*.000125 for i in range(n+1)] for d,n in zip('xyz',(32,1,64))}


class Archive:
    def __init__(self, files, path=Path('batch')):
        self.files = files
        self.path = path

    def __truediv__(self,key):
        return Archive(self.files,self.path/key)

    def with_suffix(self,ext):
        return Archive(self.files,self.path.with_suffix(ext))

    def exists(self):
        return self.path in self.files

    def read_text(self):
        return self.files[self.path]

    def put(self,value):
        self.files[self.path] = json.dumps(value) if not isinstance(value,str) else value

    def open(self):
        return io.StringIO(self.read_text())


def fixture(case,device,times=(0.,.001,.005)):
    """Equilibrium pressure plus a common gauge offset on an axisymmetric mesh."""
    T = case['T']
    fluids = []
    for key in case['fluids']:
        f = study.api.load(key,data=study.DATABASE)
        fluids.append(dict(id=key,rho=f.rho(T),mu=f.mu(T),mu_model=f.models['viscosity']['model']))
    sigma = study.api.pair(*case['fluids'],data=study.DATABASE).sigma(T)
    status = dict(status='complete',name=case['name'],mode='lowspeed',device=device,
                  precision='double' if device=='cpu' else 'single',geometry='oil_drop',level='coarse',
                  shape=[32,1,64],blocks=4,cells=2048,time=.005,steps=len(times)-1,frames=6,
                  kind='uniform',closed=True,axisymmetric=True,transport_only=False,
                  T=T,p_abs=101325,fluids=fluids,sigma=sigma,initial_volume1=study.VOLUME,
                  net_volume_in1=0,balance1=0,max_abs_balance1=0,alpha_min=0,alpha_max=1,
                  pressure_misses=0,viscous_misses=0,peak_pressure_residual=0,peak_viscous_residual=0,
                  warnings=[])
    rows = []
    for i,t in enumerate(times):
        rows.append(dict(step=i,time=t,dt=t-times[i-1] if i else 0,
                         pressure1=2000*sigma-17 if i else 0,pressure2=-17 if i else 0,
                         max_speed=0,pressure_residual=0,viscous_residual=0,alpha_min=0,alpha_max=1,
                         volume1=study.VOLUME,volume2=study.CYLINDER-study.VOLUME,inflow1=0,balance1=0))
    return status,rows


def store(base,case,device,status,rows):
    folder = base/study.BACKEND[device][0]/case['name']
    (folder/'case.json').put(case)
    (folder/'status.json').put(status)
    (folder/'axes.json').put(AXES)
    stream = io.StringIO()
    writer = csv.DictWriter(stream,fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
    (folder/'history.csv').put(stream.getvalue())
    return folder


class TestPairDrop(unittest.TestCase):
    def setUp(self):
        self.case = study.specification('roth_m50','water')

    def test_all_catalog_orders(self):
        pairs = sorted(study.api.list_pairs(data=study.DATABASE))
        expected = [(x,y,'cpu') for a,b in pairs for x,y in ((a,b),(b,a))]
        self.assertEqual(len(set(expected)),22)
        self.assertEqual(list(study.design(False)),expected)
        self.assertEqual(list(study.design(True)),expected+[(a,b,'gpu') for a,b,_ in expected])
        with patch.dict(os.environ,SOLAR_FLUIDS='/missing'),patch.object(study.subprocess,'run') as launch:
            cpu = {}
            for a,b,device in study.design(True):
                case = study.specification(a,b)
                self.assertEqual(case['T'],293.15 if 'roth_' in a+b else 298.15)
                self.assertEqual(case['initial']['shapes'][0]['fluid'],a)
                self.assertEqual(case['initial']['background'],b)
                status,rows = fixture(case,device,[i/100000 for i in range(501)])
                base = Archive({})
                store(base,case,device,status,rows)
                result = study.evaluate(base,case,device,AXES,cpu.get((a,b)))
                self.assertTrue(result['passed'],result)
                self.assertTrue(set(result)<=set(study.FIELDS))
                self.assertAlmostEqual(result['jump_Pa'],result['reference_Pa'])
                self.assertAlmostEqual(result['speed_scale_m_s'],
                                       math.sqrt(result['sigma']/(.001*max(f['rho'] for f in status['fluids']))))
                if a in study.REF or b in study.REF:
                    self.assertAlmostEqual(result['reference_Pa'],study.REF.get(a,study.REF.get(b)))
                if device=='cpu':
                    cpu[a,b] = result
                else:
                    self.assertEqual(result['cpu_jump_difference'],0.)
            launch.assert_not_called()

    def test_unequal_steps_and_pressure_sign(self):
        status,rows = fixture(self.case,'cpu')
        # 20% of the time at +20%, 80% at -5%. The signed mean cancels.
        rows[1]['pressure1'] = 1.2*82.2-17
        rows[2]['pressure1'] = .95*82.2-17
        row = study.metrics(status,rows,82.2)
        self.assertAlmostEqual(row['jump_Pa'],82.2)
        self.assertAlmostEqual(row['relative_error'],0.)
        self.assertAlmostEqual(row['relative_mae'],.08)
        self.assertAlmostEqual(row['relative_rms'],.1)
        row['device'] = 'cpu'
        study.checks(row)
        self.assertEqual(row['issues'],'relative_rms')
        for r in rows:
            r['pressure1'],r['pressure2'] = r['pressure2'],r['pressure1']
        self.assertAlmostEqual(study.metrics(status,rows,82.2)['relative_error'],2.)

    def test_no_missing_sample_and_tolerance_accounting(self):
        for device,tol in [('cpu',1.e-9),('gpu',2.e-5)]:
            status,rows = fixture(self.case,device)
            rows[1]['pressure1'] = ''
            for key in ('pressure','viscous'):
                rows[1][key+'_residual'] = tol
                rows[2][key+'_residual'] = 2*tol
                status['peak_'+key+'_residual'] = 2*tol
                status[key+'_misses'] = 1
            row = study.metrics(status,rows,82.2)
            self.assertNotIn('jump_Pa',row)
            self.assertEqual(row['pressure_misses'],1)
            self.assertEqual(row['viscous_misses'],1)
            if device=='cpu':
                row['device'] = device
                study.checks(row)
                self.assertEqual(row['issues'],'missing pressure samples / pressure_misses / viscous_misses')
            with self.assertRaisesRegex(ValueError,'tolerance record'):
                study.metrics(dict(status,pressure_misses=0),rows,82.2)

    def test_budget_and_phase_bounds(self):
        status,rows = fixture(self.case,'cpu')
        value = study.VOLUME*1.00002
        drift = value-study.VOLUME
        rows[1].update(volume1=value,volume2=study.CYLINDER-value,balance1=drift)
        status['max_abs_balance1'] = drift
        row = study.metrics(status,rows,82.2)
        self.assertAlmostEqual(row['relative_drift'],2e-5)
        self.assertAlmostEqual(row['relative_budget'],2e-5)
        row['device'] = 'cpu'
        study.checks(row)
        self.assertEqual(row['issues'],'relative_drift / relative_budget')
        rows[1]['inflow1'] = drift
        with self.assertRaisesRegex(ValueError,'phase history'):
            study.metrics(status,rows,82.2)
        rows[1]['balance1'] = 0
        status['max_abs_balance1'] = 0
        row = study.metrics(status,rows,82.2)
        row.update(device='cpu',alpha_min=-2e-6)
        study.checks(row)
        self.assertIn('fraction bounds',row['issues'])
        self.assertIn('max_abs_inflow_m3',row['issues'])
        rows[1]['volume2'] = 0
        with self.assertRaisesRegex(ValueError,'phase history'):
            study.metrics(status,rows,82.2)

    def test_device_parity_and_limits(self):
        status,rows = fixture(self.case,'cpu')
        cpu = dict(study.metrics(status,rows,82.2),device='cpu',inside='roth_m50',outside='water',
                   T_K=293.15,reference_Pa=82.2)
        for key,value in [('relative_error',.05),('relative_rms',.06),('max_speed_scaled',.05),
                          ('initial_relative_error',1.e-8),('relative_budget',1.e-6),
                          ('relative_drift',1.e-6),('warnings',1)]:
            row = dict(cpu,**{key:value})
            study.checks(row)
            self.assertEqual(row['issues'],key)
        metal = dict(cpu,device='gpu',relative_drift=1.e-5,relative_budget=1.e-5)
        study.checks(metal,cpu)
        self.assertTrue(metal['passed'])
        metal.update(jump_Pa=.997*82.2,relative_drift=1.e-4)
        study.checks(metal,cpu)
        self.assertEqual(metal['issues'],'relative_drift / cpu_jump_difference')
        self.assertAlmostEqual(metal['cpu_jump_difference'],.003)
        with self.assertRaisesRegex(ValueError,'CPU reference'):
            study.checks(metal,dict(cpu,inside='water',outside='roth_m50'))
        del cpu['jump_Pa']
        study.checks(metal,cpu)
        self.assertIn('missing CPU jump',metal['issues'])

    def test_stale_archive_or_overridden_case(self):
        case = self.case
        base = Archive({})
        status,rows = fixture(case,'cpu',[i/100000 for i in range(501)])
        folder = store(base,case,'cpu',status,rows)
        for changes in (dict(precision='single'),dict(fluids=status['fluids'][::-1]),
                        dict(sigma=.04),dict(steps=1),dict(net_volume_in1=1)):
            (folder/'status.json').put(dict(status,**changes))
            with self.subTest(changes=changes),self.assertRaises(ValueError):
                study.evaluate(base,case,'cpu',AXES)
        (folder/'status.json').put(status)
        with self.assertRaisesRegex(ValueError,'grid differs'):
            study.evaluate(base,case,'cpu',dict(AXES,x=[1,2]))
        (folder/'case.json').put(dict(case,T=298.15))
        with self.assertRaisesRegex(ValueError,'archived case'):
            study.evaluate(base,case,'cpu',AXES)
        with patch.object(study,'drop_case',return_value=dict(case,sigma={'roth_m50|water':.0411})), \
             self.assertRaisesRegex(ValueError,'static sphere protocol'):
            study.specification(*case['fluids'])
        store(base,case,'cpu',*fixture(case,'cpu'))
        with self.assertRaisesRegex(ValueError,'history'):
            study.evaluate(base,case,'cpu',AXES)

    def test_nonzero_solver_exit(self):
        base = Archive({})
        folder = base/'cpu'/self.case['name']
        marker = folder.with_suffix('.failure.json')
        marker.put(dict(case=self.case,device='cpu',exit_code=1))
        result = study.evaluate(base,self.case,'cpu',AXES)
        self.assertFalse(result['passed'])
        self.assertEqual(result['issues'],'solver exit 1')
        self.assertNotIn('jump_Pa',result)
        marker.put(dict(case=self.case,device='gpu',exit_code=1))
        with self.assertRaisesRegex(ValueError,'failure record'):
            study.evaluate(base,self.case,'cpu',AXES)

    def test_launch_arguments(self):
        base = Path('synthetic')
        for device,precision,group,exit_code in (('cpu','double','cpu',0),('gpu','single','metal',1)):
            with patch.object(Path,'write_text',autospec=True) as save,patch.object(Path,'open'), \
                 patch.object(study.subprocess,'run') as launch:
                launch.return_value.returncode = exit_code
                study.solve(base,self.case,device)
                command, = launch.call_args.args
                source = base/(self.case['name']+'.json')
                folder = base/group/self.case['name']
                self.assertEqual(list(command[:3]),[study.ROOT/'solver/bin/solar','--database',study.DATABASE])
                self.assertEqual(dict(zip(command[3::2],command[4::2])),
                                 {'--case':source,'--grid':base/'grids/oil_drop/coarse',
                                  '--device':device,'--precision':precision,'--out':folder})
                path,data = save.call_args.args
                if exit_code:
                    self.assertEqual(path,folder.with_suffix('.failure.json'))
                    self.assertEqual(json.loads(data),dict(device=device,case=self.case,exit_code=exit_code))
                else:
                    self.assertEqual(path,source)
                    self.assertEqual(json.loads(data),self.case)

    def test_boundary_swap(self):
        grid = Archive({})
        (grid/'grid.json').put(dict(command=' '.join(['box','oil_drop','coarse',*study.FLAGS])))
        lines = ['4']+[f'{b} 17 2 33' for b in range(1,5)]
        for b in range(1,5):
            lines.extend([f'Symmetry-Y {b} {s} 1 33 1 17' for s in (5,6)])
            lines.append(f'AXIS {b} 3 1 2 1 33' if b%2 else f'SLIP_WALL {b} 4 1 2 1 33')
            lines.append(f'SLIP_WALL {b} {1 if b<3 else 2} 1 17 1 2')
        lines.extend([f'ONE_TO_ONE {b} 4 1 2 1 33 {b+1} 3 1 2 1 33 FALSE' for b in (1,3)])
        lines.extend([f'ONE_TO_ONE {b} 2 1 17 1 2 {b+2} 1 1 17 1 2 FALSE' for b in (1,2)])
        neutral = grid/'grid.nmf'
        neutral.put('\n'.join(lines))
        with patch.object(study,'read_grid',return_value=((32,1,64),[(16,1,32)]*4,16)):
            study.verify_grid(grid)
            neutral.put(neutral.read_text().replace('AXIS 1','SLIP_WALL 1').replace('SLIP_WALL 2 4','AXIS 2 4'))
            with self.assertRaisesRegex(ValueError,'boundary map'):
                study.verify_grid(grid)

    def test_cli_read_and_failure_summary(self):
        argv = ['pair_drop.py','--read','synthetic','--results','new']
        template = (study.ROOT/'cases/drop_roth_m50.json').read_text()
        for metal in (False,True):
            stream = io.StringIO()
            def score(base,case,device,axes,cpu):
                a,b = case['fluids']
                if device=='gpu':
                    self.assertEqual((cpu['inside'],cpu['outside']),(a,b))
                bad = (a,b,device)==('water','air','cpu')
                return dict(inside=a,outside=b,device=device,passed=not bad,issues='solver exit 1' if bad else '')
            with patch.object(sys,'argv',argv),patch.object(Path,'exists',return_value=False), \
                 patch.object(Path,'is_dir',return_value=metal),patch.object(Path,'mkdir'), \
                 patch.object(Path,'read_text',return_value=template),patch.object(Path,'open') as output, \
                 contextlib.redirect_stdout(io.StringIO()), \
                 patch.object(study,'evaluate',side_effect=score),patch.object(study,'verify_grid'), \
                 patch.object(study.subprocess,'run') as launch:
                output.return_value.__enter__.return_value = stream
                self.assertEqual(study.main(),1)
                launch.assert_not_called()
            saved = list(csv.DictReader(io.StringIO(stream.getvalue())))
            self.assertEqual(len(saved),44 if metal else 22)
            self.assertEqual(sum(r['passed']=='False' for r in saved),1)
            self.assertEqual(list(saved[0]),study.FIELDS)


if __name__=='__main__':
    unittest.main()
