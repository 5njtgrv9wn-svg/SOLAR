#!/usr/bin/env python3
"""Offline tests for the three-dimensional spherical helium comparison."""
import io
import json
import math
from pathlib import Path
import struct
import sys
import unittest
from unittest.mock import Mock, patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'tools'))
import pole_motion
import shock_sphere as study
import shock_sphere_sensitivity as sensitivity


def ramp(x, width=.0008):
    return min(1., max(0., .5 + x/width))


def synthetic():
    # The trajectories are prescribed independently of the reference table.
    # Use 430 m/s on approach, 945 m/s in the bubble, 375 m/s on exit.
    x = [i*.0002 for i in range(-500, 376)]
    impact = .015/430
    crossing = .045/945
    axial, incident = [], []
    for i in range(91):
        t = i*2e-6
        r = t-impact
        shock = .0375-430*t
        if r > 0:
            shock = .0225-945*r if r < crossing else -.0225-375*(r-crossing)
        left, right = -.0225-120*max(0, r-crossing), .0225-185*max(0, r)
        a = [.94904*min(ramp(u-left), ramp(right-u)) for u in x]
        # Stronger leading edge of a secondary pulse behind a weak compression.
        p = [101325 + 4800*ramp(u-shock) + 30000*ramp(u-shock-.009) for u in x]
        axial.append((t, p, a))
        front = study.rise(x, [101325 + 66494.53125*ramp(u-.0375+430*t) for u in x], True)
        incident.append((t, front, (), ()))
    return x, incident, axial


class Sphere(unittest.TestCase):
    def test_case_and_jump(self):
        spec = json.loads(study.CASE.read_text())
        ambient = spec['initial']['background']
        bubble, shock = spec['initial']['regions']
        b, s = bubble['state'], shock['state']
        self.assertEqual(spec['fluids'], ['helium', 'air'])
        self.assertNotIn('eos', spec)
        self.assertEqual(spec['output']['centerline_jk'], [0, 0])
        self.assertEqual(bubble['shape'], dict(type='sphere', center=[0]*3, radius=.0225))
        self.assertEqual(shock['shape'], dict(type='halfspace', point=[.0375,0,0], normal=[-1,0,0]))
        self.assertAlmostEqual(math.sqrt(1.4*ambient['pressure']/ambient['m2']), 344)
        self.assertAlmostEqual((b['m1']+b['m2'])/ambient['m2'], .182)
        self.assertAlmostEqual(b['m2']/(b['m1']+b['m2']), .28)
        self.assertAlmostEqual(1-b['m2']/ambient['m2'], b['alpha1'])
        self.assertEqual(b['pressure'], ambient['pressure'])
        def flux(state):
            rho, p, u = state['m2'], state['pressure'], state['velocity'][0]+430
            return rho*u, rho*u*u+p, u*(3.5*p+.5*rho*u*u)
        for before, after in zip(flux(ambient), flux(s)):
            self.assertTrue(math.isclose(before, after, rel_tol=1e-13))
        self.assertEqual([d for _,_,d in study.design(True)], ['cpu', 'gpu', 'gpu', 'gpu'])
        self.assertEqual([d for _,_,d in study.design(False)], ['cpu']*3)

    def test_initial_planar_contact_and_acceleration(self):
        reference=study.planar_impact()
        self.assertAlmostEqual(reference['planar_contact_m_s'],176.67578547,places=5)
        self.assertAlmostEqual(reference['planar_refracted_m_s'],998.58611585,places=5)
        times=[(i+.5)*1e-6 for i in range(0,100,2)]
        rows=[(t,None,None,[study.R-180*t-5e5*t*t]*3) for t in times]
        v=study.acceleration(0.,rows)
        self.assertAlmostEqual(v['upstream_0_20_m_s'],189.5)
        self.assertAlmostEqual(v['upstream_40_70_m_s'],234.5)
        self.assertEqual(study.acceleration(0.,rows[3:])['upstream_0_20_m_s'],'')
        linear = [(t,None,None,[study.R-220*t]*3) for t in times]
        self.assertAlmostEqual(study.acceleration(0.,linear)['upstream_photo_delays_m_s'], 220)
        self.assertEqual(study.acceleration(0.,linear[:-11])['upstream_photo_delays_m_s'], '')

    def test_incident_speed_and_composition(self):
        self.assertEqual(sensitivity.experiment(430, False),json.loads(study.CASE.read_text()))
        with self.assertRaises(ValueError):
            sensitivity.experiment(400, True)
        reference = {(430,False):(176.676,998.586), (420,False):(157.779,984.523),
                     (430,True):(183.782,1139.926), (420,True):(164.129,1125.329)}
        self.assertEqual(set(sensitivity.MATRIX),set(reference))
        for speed, pure in sensitivity.MATRIX:
            spec = sensitivity.experiment(speed, pure)
            core, shocked = (r['state'] for r in spec['initial']['regions'])
            ambient = spec['initial']['background']
            def flux(state):
                rho, p, u = state['m2'], state['pressure'], state['velocity'][0]+speed
                return rho*u, rho*u*u+p, u*(3.5*p+.5*rho*u*u)
            for before, after in zip(flux(ambient),flux(shocked)):
                self.assertTrue(math.isclose(before,after,rel_tol=1e-13))
            if pure:
                self.assertEqual(core['m2'],0)
                self.assertEqual(core['alpha1'],1)
                self.assertAlmostEqual(math.sqrt(5*core['pressure']/(3*core['m1'])),1010)
            planar = study.planar_impact(spec)
            contact, wave = reference[speed,pure]
            self.assertAlmostEqual(planar['planar_contact_m_s'],contact,places=3)
            self.assertAlmostEqual(planar['planar_refracted_m_s'],wave,places=3)

    def test_refinement(self):
        self.assertEqual([tag for tag,*_ in sensitivity.plan(False)],
                         ['mix430','mix420','pure430','pure420'])
        design = list(sensitivity.plan(True))
        self.assertEqual(len({t[0] for t in design}),8)
        self.assertEqual({(l,s,c['cfl']) for _,l,s,_,c in design},
                         {(l,s,c) for l,c in [('medium',.4),('fine',.4),('fine',.2),('extra',.4)]
                          for s in (430,420)})
        runs,rows = [],[]
        for tag,level,speed,pure,spec in design:
            self.assertFalse(pure)
            cfl = spec['cfl']
            self.assertEqual(spec,dict(sensitivity.experiment(speed,False),cfl=cfl))
            runs.append(dict(series=tag,level=level,cfl=cfl,incident_input_m_s=speed,issues=''))
            q = speed+{'medium':1,'fine':3,'extra':6}[level]+(7 if cfl==.2 else 0)
            rows.append(dict(series=tag,feature='upstream',level25_m_s=q-2,speed_m_s=q,
                             level75_m_s=q+3,issues='outside experimental band'))
        for r in sensitivity.changes(runs,rows):
            mesh_change = {'medium':'','fine':2,'extra':3}[r['level']] if r['cfl']==.4 else ''
            self.assertEqual(r['mesh_change_m_s'],mesh_change)
            self.assertEqual(r['cfl_change_m_s'],7 if r['cfl']==.2 else '')
            self.assertEqual(r['input_change_m_s'],-10 if r['incident_input_m_s']==420 else '')
            self.assertEqual(r['threshold_span_m_s'],5)
            self.assertEqual(r['feature_issues'],'outside experimental band')
        rows[-1]['speed_m_s']=''
        last=list(sensitivity.changes(runs,rows))[-1]
        for key in ('threshold_span_m_s','input_change_m_s','mesh_change_m_s'):
            self.assertEqual(last[key],'')

    def test_probe_coordinates(self):
        probes = json.loads(study.CASE.read_text())['output']['probes']
        for nx, ny, nz in (*study.REFINED.values(),*study.SHORT.values()):
            length = study.extent((nx,ny,nz))[0]
            faces = [-.105+i*length/nx for i in range(nx+1)]
            for loc in (-.0225, .0225, .0375):
                self.assertLess(min(abs(f-loc) for f in faces), 1e-14)
            records = []
            for j, (x,y,z) in enumerate(probes):
                self.assertGreater(y, .0225)
                # Interpolate a ramp with centre 30 mm using containing cell centres.
                xc = -.105+(math.floor((x+.105)*nx/length)+.5)*length/nx
                records.append(dict(step=0, time=0, probe=j, x=x, y=y, z=z, m1=0, m2=1,
                                    alpha1=0, p=101325+66494.53125*ramp(xc-.03, .006)))
            with patch.object(study, 'read_series', return_value=records):
                row, = study.incident_rows(Path('.'), probes, faces, [dict(step=0, time=0)])
                self.assertAlmostEqual(row[1][1], .03)
                records[0]['y'] = 0
                with self.assertRaises(ValueError):
                    study.incident_rows(Path('.'), probes, faces, [dict(step=0, time=0)])

    def test_recovery_and_rejection(self):
        x, incident, samples = synthetic()
        axial = study.tracks(x, samples)
        info, rows = study.fits(incident, axial)
        self.assertAlmostEqual(info['impact_us'], 15000/430)
        for r, u, ref in zip(rows, [430,945,185,375], [420,960,190,365]):
            self.assertFalse(r['issues'], r)
            self.assertEqual(r['target_m_s'], ref)
            self.assertEqual(r['tolerance_m_s'], ref/10)
            for k in ('level25_m_s', 'speed_m_s', 'level75_m_s', 'secant_m_s'):
                self.assertAlmostEqual(r[k], u)
        with self.assertRaises(ValueError):
            study.fits(incident[::4], axial)
        self.assertTrue(study.fits(incident, axial[::4])[1][1]['issues'])
        # One frame with an extra resolved helium interval invalidates both affected tracks.
        for i in range(30, 50):
            samples[25][2][i] = .95
        _, bad = study.fits(incident, study.tracks(x, samples))
        self.assertTrue(bad[1]['issues'] and bad[2]['issues'])
        self.assertFalse(bad[3]['issues'])
        samples[25][1][0] = float('nan')
        with self.assertRaises(ValueError):
            study.tracks(x, samples)

    def test_front_must_be_in_correct_gas(self):
        x = list(range(8))
        for p in ([101325]*3+[130000]+[101325]*4, [101325]*2+[102000]*6):
            self.assertEqual(study.rise(x, p), study.MISSING)
        row = (0, (.01,)*3, (-.02,)*3, (.02,)*3)
        self.assertEqual(study.positioned(row, 'transmitted')[1], study.MISSING)
        self.assertEqual(study.positioned(row, 'refracted'), row)
        self.assertEqual(study.positioned((0, (-.03,)*3, *row[2:]), 'refracted')[1], study.MISSING)

    def test_velocity_exchange_and_field_checks(self):
        shape = (3, 2, 2)
        q = {k: [0.]*12 for k in study.FIELDS['compressible']}
        for key in ('alpha2', 'active', 'm2', 'rho', 'E'):
            q[key] = [1.]*12
        q['p'] = [101325.]*12
        q['v'][4] = q['w'][7] = 15
        self.assertEqual(study.symmetry(q, shape), 0)
        q['w'][7] = 0
        self.assertGreater(study.symmetry(q, shape), 0)
        q['w'][7] = 15
        q['p'][4] += 1000
        self.assertGreater(study.field_checks(q, shape)[1], 0)
        q['alpha1'][0] = .2
        with self.assertRaises(ValueError):
            study.field_checks(q, shape)

    def test_saved_field_and_parity(self):
        out = json.loads(study.CASE.read_text())['output']
        s = dict(shape=[3,2,2], cells=12, frames=7, steps=48)
        p, a = [101325, 101325, 167819.53125], [0, .3, 0]
        rho = [study.RHO0, 1., study.RHO0*10/7]
        state = dict(alpha1=a, alpha2=[1,.7,1], u=[0,0,-129], v=[0]*3, w=[0]*3, p=p,
                     active=[1]*3, m1=[0,.1,0], m2=[rho[0],.9,rho[2]], E=[3e5]*3, rho=rho)
        binary = b''.join(struct.pack('<12f', *(v*4)) for v in state.values())
        raw = Mock()
        raw.open.side_effect = lambda mode: io.BytesIO(binary)
        history = [dict(step=i*8, time=i*30e-6) for i in range(7)]
        samples = [(i*2e-6, p, a) for i in range(91)]
        def frame(folder, status, i, fields):
            return raw, i*30e-6, i*8
        with patch.object(study, 'frame_info', side_effect=frame):
            metrics, final = study.snapshots(None, s, out, history, samples)
            self.assertLess(metrics['end_drift'], 1e-6)
            self.assertEqual(metrics['symmetry'], 0)
            samples[15] = (30e-6, p, [0,0,0])
            with self.assertRaisesRegex(ValueError, 'centerline'):
                study.snapshots(None, s, out, history, samples)
        r = dict(series='metal')
        fields = dict(p=final['p'], alpha1=[0]*12)
        row = dict(speed_m_s=190, target_m_s=190)
        study.compare(r, [row], fields, [dict(speed_m_s=188.1)], final)
        self.assertAlmostEqual(r['parity_speed'], .01)
        self.assertEqual(r['parity_p'], 0)
        self.assertEqual(r['parity_alpha1'], 1)

    def test_budgets(self):
        extrema = dict(min_m1=0, min_m2=0, alpha_min=0, alpha_max=.95, min_pressure=90000,
                       min_sound_speed_sq=1, retries=0, first_order_steps=0, repair_patches=0)
        s = dict(**extrema, peak_cfl=.4, steps=2, time=.01, budgets={},shape=list(study.SHAPES['coarse']))
        a, b = [dict(**extrema, step=i, cfl=.4, time=i*.005) for i in (0,2)]
        for key, v in zip(study.CONSERVED, (1.87373349212752e-6, 1, -1, 0, 0, 10)):
            flux = .25 if key != 'mass1' else 0
            a[key], b[key] = v, v+flux
            a['inflow_'+key], b['inflow_'+key] = 0, flux
            a['balance_'+key] = b['balance_'+key] = 0
            s['budgets'][key] = dict(initial=v, inflow=flux, balance=0, max_abs_balance=0)
        spec = json.loads(study.CASE.read_text())
        totals = study.account([a,b], s, spec)
        self.assertLess(max(totals.values()), 1e-14)
        r = dict(**s, **totals, device='cpu', series='coarse', end_drift=0, symmetry=0,
                 impact_shift_us=0, incoming_residual_m=0)
        self.assertEqual(study.failures(r), [])
        for k in study.CONSERVED:
            self.assertIn('rel_'+k, study.failures(dict(r, **{'rel_'+k: 1e-8})))
        b['inflow_momentum_z'] = 0
        with self.assertRaises(ValueError):
            study.account([a,b], s, spec)


class Motion(unittest.TestCase):
    def test_interpolation_and_sign(self):
        gas, pressure_term = pole_motion.axial_sample(
            list(range(6)), [-2*i for i in range(6)], [4*i+7 for i in range(6)], [2]*6, 2.25)
        self.assertEqual((gas,pressure_term),(4.5,2))
        times = [i*2e-6 for i in range(5)]
        self.assertAlmostEqual(pole_motion.secant(times,[.022-210*t for t in times],2),210)
        with self.assertRaises(ValueError):
            pole_motion.secant(times,[None]*5,2)

    def test_projection(self):
        rows = [[0,1,1,0,0],[0,1,1,1,0],[0,0,1,0,0],[0]*5]
        self.assertEqual(pole_motion.edge(list(range(5)),rows,.5),(2.5,3.5,1,2))
        with self.assertRaises(ValueError):
            pole_motion.edge(list(range(5)),rows[2:],.5)


if __name__ == '__main__':
    unittest.main()
