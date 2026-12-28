#!/usr/bin/env python3
"""Synthetic moving contacts and in-memory archives. No mesh or solver executable required."""
import csv
import contextlib
import io
import json
import math
from pathlib import Path
import struct
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
import contact_travel as study


class Archive:
    def __init__(self,files,path=Path('run-100')):
        self.files,self.path = files,path

    def __truediv__(self,key):
        return Archive(self.files,self.path/key)

    def with_suffix(self,suffix):
        return Archive(self.files,self.path.with_suffix(suffix))

    @property
    def name(self):
        return self.path.name

    def exists(self):
        return self.path in self.files

    def put(self,value):
        self.files[self.path] = value if isinstance(value,(bytes,str)) else json.dumps(value)

    def read_text(self,encoding='utf-8'):
        return self.files[self.path]

    def stat(self):
        return SimpleNamespace(st_size=len(self.files[self.path]))

    def open(self,mode='r'):
        return (io.BytesIO if 'b' in mode else io.StringIO)(self.files[self.path])


def csv_table(rows):
    stream = io.StringIO()
    writer = csv.DictWriter(stream,fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def mesh(path):
    grid = path/'grids/tube/coarse'
    (grid/'grid.json').put(dict(command='box tube coarse --size 1 0.01 --cells 100 1 --blocks 2 1 '
                                '--any-count --side xmin=OPEN --side xmax=OUTFLOW',
                                names=['left','front','back','bottom','top','right','front','back','bottom','top'],
                                geometry='tube',level='coarse',kind='uniform',cells_total=100,cells_per_block=[50,50]))
    (grid/'grid.nmf').put("""# Two blocks
2
1 51 2 2
2 51 2 2
OPEN 1 3 1 2 1 2
Symmetry-Y 1 5 1 2 1 51
Symmetry-Y 1 6 1 2 1 51
WALL 1 1 1 51 1 2
WALL 1 2 1 51 1 2
OUTFLOW 2 4 1 2 1 2
Symmetry-Y 2 5 1 2 1 51
Symmetry-Y 2 6 1 2 1 51
WALL 2 1 1 51 1 2
WALL 2 2 1 51 1 2
ONE_TO_ONE 1 4 1 2 1 2 2 3 1 2 1 2 FALSE
""")
    data = bytearray(struct.pack('<7i',2,51,2,2,51,2,2))
    for start in (0,50):
        pts = [((start+i)/100,j/100,k/100) for k in range(2) for j in range(2) for i in range(51)]
        for coords in zip(*pts):
            data.extend(struct.pack('<204d',*coords))
    (grid/'grid.x').put(bytes(data))
    (path/'run/axes.json').put(dict(x=[i/100 for i in range(101)],y=[0,.01],z=[0,.01]))


def archive():
    path = Archive({})
    mesh(path)
    folder = path/'run'
    spec = study.specification(2)
    (path/'input.json').put(spec)
    (folder/'case.json').put(spec)
    fluids = [dict(id=f,source='case',**spec['eos'][f]) for f in ('water','air')]
    status = dict(status='complete',name='contact_travel',mode='compressible',geometry='tube',level='coarse',
                  cells=100,shape=[100,1,1],blocks=2,device='cpu',precision='double',fluids=fluids,
                  time=.01,cfl=.4,order=2,frames=41,steps=4000,peak_cfl=.37,budgets={})
    stats = dict(min_m1=0,min_m2=0,min_pressure=101325,min_sound_speed_sq=117819,
                 alpha_min=0,alpha_max=1,retries=0,repair_patches=0,first_order_steps=0)
    status.update(stats)
    # Artificial totals from the length occupied by each pure phase.
    ew,ea = (101325+6.12*343e6)/5.12+50000,101325/.4+60.2
    totals = dict(mass1=(1000,0),mass2=(0,1.204),momentum_x=(10000,12.04),
                  momentum_y=(0,0),momentum_z=(0,0),energy=(ew,ea))
    rows = []
    for i in range(4001):
        t = i/400000 if i%100 else (i//100)*.00025
        x = .5+10*t
        row = dict(step=i,time=t,dt=t-rows[-1]['time'] if i else 0,
                   cfl=.37 if i else 0,max_speed=10,**stats)
        for name,(l,r) in totals.items():
            val = (l*x+r*(1-x))*1e-4
            transfer = 1e-4*(x-.5)*(l-r)
            if not i:
                status['budgets'][name] = dict(initial=val,max_abs_balance=0.)
            book = status['budgets'][name]
            balance = val-book['initial']-transfer
            book.update(inflow=transfer,balance=balance,max_abs_balance=max(book['max_abs_balance'],abs(balance)))
            row[name],row['inflow_'+name],row['balance_'+name] = val,transfer,balance
        rows.append(row)
    (folder/'history.csv').put(csv_table(rows))
    (folder/'status.json').put(status)
    fields = study.FIELDS['compressible']
    for k in range(41):
        stem = f'fields_{k:06d}'
        (folder/(stem+'.json')).put(dict(time=k*.00025,step=k*100,file=stem+'.bin',axes='axes.json',dtype='<f4',
                                        layout='variable,k,j,i',shape=[11,1,1,100],variables=list(fields),
                                        units=list(fields.values()),fluids=['water','air']))
        # Equal deficits and excesses in the cells straddling the projected jump.
        cells,rem = divmod(200+k,4)
        a = [1.]*cells+[rem/4]+[0.]*(99-cells)
        if k:
            a[cells-1] -= 1/32
            a[cells+int(rem>0)] += 1/32
        data,solution = [],[]
        for i,c in enumerate(a):
            m1,m2 = 1000*c,1.204*(1-c)
            density = m1+m2
            energy = c*ew+(1-c)*ea
            data.append(dict(alpha1=c,alpha2=1-c,p=101325,u=10,v=0,w=0,m1=m1,m2=m2,E=energy,rho=density,active=1))
            solution.append(dict(x=(i+.5)/100,m1=m1,m2=m2,momentum=10*density,energy=energy,alpha=c,
                                 rho=density,u=10,p=101325))
        (folder/(stem+'.bin')).put(b''.join(struct.pack('<100f',*(r[key] for r in data)) for key in fields))
    (folder/'solution.csv').put(csv_table(solution))
    return path


class TestContact(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.files = archive().files

    def setUp(self):
        self.base = Archive(self.files.copy())

    def test_projected_and_sharp_norms(self):
        for n,fraction,projection in ((100,.25,.00375),(200,.5,.0025),(400,0,0),(800,0,0),(1600,0,0)):
            x,theta,c = study.reference(n,1)
            self.assertEqual((x,theta),(.5025,fraction))
            self.assertAlmostEqual(math.fsum(c)/n,x)
            self.assertEqual(study.norms(c,c,1.,0.,1.),(0.,projection,projection))
            # A representative near-exact solution, differing only in the cut cell.
            q = list(c)
            q[math.floor(201*n/400)] = .375
            for numerical in (q,c):
                avg,sharp,bound = study.norms(numerical,c,1,0,1)
                self.assertLessEqual(max(avg,bound-avg),sharp+1e-15)
                self.assertLessEqual(sharp,avg+bound+1e-15)
            x,theta,c = study.reference(n,40)
            self.assertEqual((x,theta),(.6,0))
            self.assertEqual(math.fsum(c),.6*n)

    def test_short_time_density_intervals(self):
        # The historical cell-average errors alone suffice. Use the printed
        # relative errors and no numerical profiles or solver output.
        previous = math.inf
        for n,error in [(100,.00032321247599),(200,.00078463349059),(400,.0023989283111)]:
            x,_,c = study.reference(n,1)
            density = [1000*a+1.204*(1-a) for a in c]
            scale = 1000*x+1.204*(1-x)
            self.assertAlmostEqual(scale,503.09899)
            avg,sharp,projection = study.norms(density,c,1000,1.204,scale)
            self.assertEqual(avg,0.)
            self.assertAlmostEqual(sharp,projection)
            low,high = max(error,projection-error),projection+error
            self.assertLess(high,previous)
            previous = low

    def test_subcell_transport(self):
        # Two half-cell upwind sweeps place 3/4 and 1/4 in the first two receiving cells.
        _,_,c = study.reference(400,1)
        q = c[:]
        q[200:202] = [.75,.25]
        prediction = study.upwind_subcell(400,1,2*math.log(.5))
        self.assertAlmostEqual(prediction,study.norms(q,c,1,0,1)[0])
        self.assertIsNone(study.upwind_subcell(400,2,0))
        self.assertAlmostEqual(study.upwind_subcell(100,1,math.log(.75)),0.)
        self.assertAlmostEqual(study.upwind_subcell(100,1,2*math.log(.875)),2*.125**2/100)

    def test_position_and_width(self):
        _,_,c = study.reference(100,1)
        self.assertAlmostEqual(study.crossing(c,.5),.5016666666666667)
        _,_,a = study.reference(100,40)
        self.assertAlmostEqual(study.crossing(a,.5),.6)
        self.assertAlmostEqual(study.crossing(a,.1)-study.crossing(a,.9),.008)
        self.assertIsNone(study.crossing([1,0,1,0],.5))
        self.assertIsNone(study.crossing([0,1],.5))
        self.assertIsNone(study.crossing([1,1],.5))

    def test_end_to_end(self):
        with patch.object(study.subprocess,'run') as launch:
            row,frames = study.assess(self.base,100,2)
            launch.assert_not_called()
        self.assertEqual(row['issues'],[])
        self.assertEqual(len(frames),41)
        self.assertEqual(frames[1]['cut_fraction'],.25)
        self.assertAlmostEqual(row['L1_alpha'],2/32/100)
        self.assertAlmostEqual(row['L1_rho'],row['L1_alpha']*998.796/(600+.4*1.204))
        self.assertEqual(row['L1_rho'],row['L1_rho_sharp'])
        self.assertAlmostEqual(row['density_integral_kg_m2'],600+.4*1.204)
        self.assertAlmostEqual(row['contact_m'],.6)
        self.assertGreater(frames[0]['L1_rho'],0)  # 1.204 is not exact in binary32.
        self.assertGreater(abs(row['rounding_delta_L1_rho']),0)
        self.assertLess(row['final_balance_energy'],1.e-14)
        self.assertLess(row['peak_inventory_error'],1.e-14)

    def test_mesh_join_and_boundary(self):
        grid = self.base/'grids/tube/coarse'
        nmf = grid/'grid.nmf'
        for a,b in [('OPEN','OUTFLOW'),('ONE_TO_ONE 1 4','ONE_TO_ONE 1 3'),('FALSE','TRUE')]:
            nmf.put(self.files[nmf.path].replace(a,b))
            with self.subTest(a=a),self.assertRaisesRegex(ValueError,'boundary or block join'):
                study.grid_axes(grid,100)
        nmf.put(self.files[nmf.path])
        # Swap complete coordinate blocks. The union of grid lines is unchanged.
        coords = grid/'grid.x'
        raw = self.files[coords.path]
        middle = 28+(len(raw)-28)//2
        coords.put(raw[:28]+raw[middle:]+raw[28:middle])
        with self.assertRaisesRegex(ValueError,'block coordinates'):
            study.grid_axes(grid,100)

    def test_stale_case_and_precision(self):
        folder = self.base/'run'
        status = folder/'status.json'
        data = json.loads(status.read_text())
        for key,value in (('precision','single'),('order',1),('time',.00025),('cells',200)):
            status.put(dict(data,**{key:value}))
            with self.subTest(key=key),self.assertRaisesRegex(ValueError,key):
                study.assess(self.base,100,2)
        status.put(data)
        case = folder/'case.json'
        case.put(dict(study.specification(2),t_end=.00025))
        with self.assertRaisesRegex(ValueError,'archived case'):
            study.assess(self.base,100,2)

    def test_history_and_schedule(self):
        folder = self.base/'run'
        status = json.loads((folder/'status.json').read_text())
        status['budgets']['energy']['max_abs_balance'] = 0.1
        with self.assertRaisesRegex(ValueError,'energy budget'):
            study.history((folder/'history.csv').open(),status,100)
        hist = folder/'history.csv'
        original = hist.read_text().splitlines()
        hist.put('\n'.join(original[:15]+original[16:]))
        with self.assertRaisesRegex(ValueError,'history'):
            study.assess(self.base,100,2)
        hist.put(self.files[hist.path])
        meta = folder/'fields_000013.json'
        record = json.loads(meta.read_text())
        for key,value in (('time',.00025),('step',1200),('dtype','<f8'),('fluids',['air','water'])):
            meta.put(dict(record,**{key:value}))
            with self.subTest(key=key),self.assertRaises(ValueError):
                study.assess(self.base,100,2)

    def test_full_precision_consistency(self):
        folder = self.base/'run'
        status = json.loads((folder/'status.json').read_text())
        _,samples = study.history((folder/'history.csv').open(),status,100)
        last = samples[-1][0]
        q = study.snapshot(folder,status,40,last)
        csv_path = folder/'solution.csv'
        for key,why in [('energy','pressure'),('rho','mass or velocity'),('x','solution row')]:
            rows = list(csv.DictReader(csv_path.open()))
            rows[3][key] = float(rows[3][key])+.01
            with self.subTest(key=key),self.assertRaisesRegex(ValueError,why):
                study.final_solution(io.StringIO(csv_table(rows)),100,q,last)
        q['rho'][2] += .1
        with self.assertRaisesRegex(ValueError,'final snapshot'):
            study.final_solution(csv_path.open(),100,q,last)

    def test_criteria_and_refinement(self):
        baseline,frames = study.assess(self.base,100,2)
        for key,value in [('peak_inventory_error',1e-9),('final_balance_energy',1e-9),('Linf_p',1e-8),
                          ('alpha_min',-2e-9),('retries',1),('first_order_steps',1),('transverse',1e-7)]:
            with self.subTest(key=key):
                self.assertTrue(study.checks(dict(baseline,**{key:value}),frames))
        rows = [dict(n=n,order=order,L1_rho=1/n,L1_alpha=1/n,issues=[])
                for order in (1,2) for n in study.SIZES]
        rows[1]['L1_rho'] = 1./80 # No monotonicity condition at an intermediate grid.
        rows[-1]['L1_alpha'] = rows[0]['L1_alpha']
        study.compare(rows)
        self.assertTrue(rows[1]['passed'])
        self.assertLess(rows[1]['rate_L1_rho'],0)
        self.assertIsNone(rows[5]['rate_L1_rho'])
        self.assertEqual(rows[-1]['rate_L1_rho'],1.)
        self.assertFalse(rows[-1]['passed'])
        self.assertEqual(rows[-1]['issues'],'no reduction in L1_alpha')

    def test_failed_solve(self):
        marker = self.base/'failure.json'
        marker.put(dict(n=100,order=2,exit_code=2))
        row,frames = study.assess(self.base,100,2)
        self.assertEqual(frames,[])
        self.assertEqual(row['issues'],['solver exit 2'])
        self.assertNotIn('L1_rho',row)
        marker.put(dict(n=200,order=2,exit_code=2))
        with self.assertRaisesRegex(ValueError,'failure record'):
            study.assess(self.base,100,2)

    def test_rescore_cli(self):
        def fake(path,n,order):
            return dict(n=n,order=order,L1_rho=1/n,L1_alpha=1/n,issues=[]),[dict(n=n,order=order)]
        argv = ['contact_travel.py','--read','batch','--results','review']
        with patch.object(sys,'argv',argv),patch.object(Path,'exists',return_value=False), \
             patch.object(Path,'mkdir'),patch.object(study,'assess',side_effect=fake), \
             patch.object(study,'write') as save,patch.object(study,'solve') as solve, \
             contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(study.main(),0)
        solve.assert_not_called()
        self.assertEqual([call.args[0].name for call in save.call_args_list],
                         ['contact_travel.csv','contact_travel_frames.csv'])
        self.assertEqual(len(save.call_args_list[0].args[1]),10)


if __name__=='__main__':
    unittest.main()
