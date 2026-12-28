#!/usr/bin/env python3
"""Offline checks of the three-dimensional reversible VOF benchmark."""
import csv
import io
import itertools
import json
import math
from pathlib import Path
import struct
import sys
import unittest
from unittest.mock import Mock, patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'tools'))
import deformation as study


def velocity(n, t):
    # Compute face integrals by differencing sin² independently of the scorer.
    a = [math.sin(math.pi*i/n)**2 for i in range(n+1)]
    d = [(hi-lo)*n/math.pi for lo,hi in zip(a,a[1:])]
    f = math.cos(math.pi*t/3)
    for k,j,i in itertools.product(range(n),repeat=3):
        u = [(2*f)*a[x]*d[j]*d[k] for x in (i,i+1)]
        v = [-f*d[i]*a[y]*d[k] for y in (j,j+1)]
        w = [-f*d[i]*d[j]*a[z] for z in (k,k+1)]
        div = (u[1]-u[0])+(v[1]-v[0])+(w[1]-w[0])
        yield sum(u)/2, sum(v)/2, sum(w)/2, div


def passing(n, error, device='cpu'):
    return dict(n=n, device=device, E1=error, alpha_min=0, alpha_max=1, peak_drift=0,
                peak_budget=0, divergence_dt=0, speed_phase_error=0, velocity_error=0,
                centroid_error=0, initial_error=0, mid_displacement=1.6)


class TestDeformation(unittest.TestCase):
    def test_design(self):
        self.assertEqual([t for t,_,_ in study.design(True)], ['cpu32','metal32','metal64','metal96','metal128'])
        self.assertEqual([t for t,_,_ in study.design(False)], ['cpu32','cpu64','cpu96'])
        self.assertEqual(study.specification(32), json.loads(study.CASE.read_text()))
        for n in (32,64,96,128):
            s = study.specification(n)
            self.assertTrue(s['transport_only'])
            self.assertEqual(s['vortex_period'], 3)
            self.assertEqual(s['initial']['shapes'], [dict(type='sphere', fluid='water', center=[.35]*3, radius=.15)])
            self.assertEqual(s['dt_max']*24*n, s['t_end'])
            self.assertEqual(s['output']['every']/s['dt_max'], 3*n)
            self.assertEqual(s['output']['history_every']*s['dt_max'], 1/32)
            self.assertEqual(sum('SLIP_WALL' in flag for flag in study.flags(n)), 6)

    def test_velocity(self):
        n = 8
        for t in (0, .375, 1.5, 2.25, 3):
            *uvw, div = zip(*velocity(n,t))
            self.assertLess(max(map(abs,div)), 1e-14)
            for component, v in enumerate(uvw):
                self.assertLess(study.velocity_error(v,component,n,t), 1e-14)
        self.assertGreater(study.velocity_error(uvw[0],0,n,0), 1.)
        self.assertGreater(study.velocity_error(uvw[1],2,n,3), .5)
        # The product of the squared sines has zero material derivative.
        xyz = [.31, .43, .27]
        a = [math.sin(math.pi*x)**2 for x in xyz]
        b = [math.sin(2*math.pi*x) for x in xyz]
        velocity_dot_grad = sum(m*a[i]*b[j]*b[k]*math.pi*b[i]*a[j]*a[k]
                                for i,j,k,m in ((0,1,2,2),(1,2,0,-1),(2,0,1,-1)))
        self.assertAlmostEqual(velocity_dot_grad, 0)

    def test_snapshot(self):
        n = 4
        raw = Mock()
        c = [0.,.2,.8,1.]*(n*n)
        u,v,w,_ = zip(*velocity(n,0))
        def read(mode):
            fields = (c,[1-x for x in c],u,v,w,[0.]*len(c),[1.]*len(c))
            return io.BytesIO(b''.join(struct.pack('<64f',*f) for f in fields))
        raw.open.side_effect = read
        self.assertLess(study.field(raw,n,0)[1], 1e-6)
        self.assertGreater(study.field(raw,n,3)[1], 1)
        c[5] = 1.01
        with self.assertRaisesRegex(ValueError,'unbounded'):
            study.field(raw,n,0)

    def test_shape_and_topology(self):
        c = [0.]*27
        c[0], c[1], c[2] = 1., .25, .75
        self.assertEqual(study.topology(c,3,.2), (0,1))
        self.assertEqual(study.topology(c,3,.5), (.125,2))
        # Flattening the domain must not connect opposite row ends.
        c[3] = 1.
        c[0] = 0.
        self.assertEqual(study.topology(c,3,.5)[1], 2)
        self.assertAlmostEqual(study.exchange(c,3), 2/27)
        d = c.copy()
        d[3], d[9] = 0., 1.
        self.assertAlmostEqual(study.l1(c,d), 2/27)
        self.assertEqual(study.moments(c,3)['volume'], study.moments(d,3)['volume'])
        self.assertAlmostEqual(study.moments(c,3)['y'], study.moments(d,3)['z'])
        self.assertAlmostEqual(study.moments(c,3)['invariant'], study.moments(d,3)['invariant'])

    def test_schedule_and_budget(self):
        n = 96
        rows = [dict(time=i/32,step=i*24,dt=1/(8*n) if i else 0,
                     volume1=.125,volume2=.875,inflow1=0,balance1=0,alpha_min=0,alpha_max=1,
                     pressure_iterations=0,viscous_iterations=0,max_divergence=0,
                     max_speed=2*abs(math.cos(math.pi*i/96))) for i in range(97)]
        s = dict(frames=9,steps=24*n,initial_volume1=.125,net_volume_in1=0,max_abs_balance1=0,
                 balance1=0,alpha_min=0,alpha_max=1,peak_divergence=0)
        self.assertLess(study.history(rows,s,n)['speed_phase_error'], 1e-14)
        with self.assertRaises(ValueError):
            study.history(rows[:8]+rows[9:],s,n)
        rows[20].update(volume1=.25,volume2=.75,balance1=.125)
        with self.assertRaisesRegex(ValueError,'budgets'):
            study.history(rows,s,n)
        s['max_abs_balance1'] = .125
        self.assertEqual(study.history(rows,s,n)['peak_drift'], 1.)

    def test_synthetic_archive(self):
        # Exchange the contents of two neighbouring cells and then reverse the move.
        n = 4
        s = dict(frames=9,steps=96,blocks=8,precision='double',initial_volume1=1/64,net_volume_in1=0,
                 max_abs_balance1=0,balance1=0,alpha_min=0,alpha_max=1,peak_divergence=0)
        history = io.StringIO()
        writer = csv.writer(history)
        writer.writerow('step time dt volume1 volume2 inflow1 balance1 alpha_min alpha_max '
                        'pressure_iterations viscous_iterations max_divergence max_speed centroid_z'.split())
        for i in range(97):
            writer.writerow([i,i/32,1/32 if i else 0,1/64,63/64,0,0,0,1,0,0,0,
                             2*abs(math.cos(math.pi*i/96)),.375])
        def frame(folder,status,i,fields):
            t = i*.375
            c = [0.]*64
            c[21], c[22] = abs(i-4)/4, 1-abs(i-4)/4
            u,v,w,_ = zip(*velocity(n,t))
            data = (c,[1-x for x in c],u,v,w,[0.]*64,[1.]*64)
            raw = Mock()
            raw.open.return_value = io.BytesIO(b''.join(struct.pack('<64f',*f) for f in data))
            return raw,t,12*i
        spec = study.specification(n)
        with patch.object(study,'specification',return_value=spec), patch.object(study,'verify_grid'), \
                patch.object(Path,'read_text',return_value='{}'), \
                patch.object(Path,'open',return_value=io.StringIO(history.getvalue())), \
                patch.object(study,'checked_run',return_value=s), patch.object(study,'frame_info',side_effect=frame):
            row, frames, _ = study.assess(Path('.'),'synthetic',n,'cpu')
        self.assertEqual(len(frames),9)
        self.assertEqual(row['mid_displacement'],2.)
        self.assertEqual(row['peak_interior_reversal'],0.)
        self.assertEqual([row[k] for k in ('E1','E2','E3')], [0.]*3)

    def test_gates_and_rates(self):
        first, second, third = [passing(n, .01*(32/n)**1.5) for n in (32,64,96)]
        study.checks(third, second, first)
        self.assertTrue(third['passed'])
        self.assertAlmostEqual(third['order'], 1.5)
        self.assertAlmostEqual(third['overall_order'], 1.5)
        second['E1'] = third['E1']/2
        study.checks(third, second, first)
        self.assertIn('nondecreasing', third['issues'])
        frozen = passing(32,0.)
        frozen['mid_displacement'] = 0
        study.checks(frozen, None, frozen)
        self.assertFalse(frozen['passed'])
        metal = passing(32,.008,'gpu')
        cpu_pair = ([0.,1.],[0.,1.])
        study.checks(metal,first,metal,cpu_pair,cpu_pair)
        self.assertTrue(metal['passed'])
        study.checks(metal,first,metal,cpu_pair,([1.,0.],[0.,1.]))
        self.assertEqual(metal['issues'],'cpu_mid')

    def test_grid(self):
        n, shape = 32, (32,)*3
        header = ['8'] + [f'{i} 17 17 17' for i in range(1,9)]
        faces = []
        for b,(z,y,x) in enumerate(itertools.product((0,1),repeat=3),1):
            for low,bit,offset in ((3,x,1),(5,y,2),(1,z,4)):
                faces.append(f'SLIP_WALL {b} {low+bit} 1 17 1 17')
                if not bit:
                    faces.append(f'ONE_TO_ONE {b} {low+1} 1 17 1 17 {b+offset} {low} 1 17 1 17 FALSE')
        def contents(path):
            if path.suffix == '.nmf':
                return '\n'.join(header+faces)
            return json.dumps(dict(command=' '.join(['box','deformation','coarse',*study.flags(n)])))
        with patch.object(study,'read_grid', return_value=(shape,[(16,)*3]*8,24)), patch.object(Path,'read_text',contents):
            study.verify_grid(Path('.'),n,{})
            faces[0] = faces[0].replace('SLIP_WALL','OPEN')
            with self.assertRaisesRegex(ValueError,'exterior'):
                study.verify_grid(Path('.'),n,{})


if __name__ == '__main__':
    unittest.main()
