"""Closed-form displacement and snapshot moment checks."""
import json
import math
from pathlib import Path
import struct
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
from trajectory import FIELDS,cell_weights,displacement,moments,snapshots


class Trajectory(unittest.TestCase):
    def test_fall_with_constant_acceleration(self):
        # z=3−t². On nonuniform intervals the two one-sided rules have
        # opposite errors of magnitude sum(h²), trapezoids are exact.
        t = [0,.125,.5,1.]
        rows = [(s,3-s*s,-2*s) for s in t]
        result = displacement(rows)
        offset = sum((b-a)**2 for a,b in zip(t,t[1:]))
        self.assertEqual(result['left_error_m'],offset)
        self.assertEqual(result['right_error_m'],-offset)
        self.assertEqual(result['delta_z_m'],-1)
        self.assertEqual(result['peak_abs_m'],0)
        self.assertEqual(result['peak_rel'],0)

    def test_returns(self):
        s = displacement([(0,0,0),(1,2,0),(2,0,0)])
        self.assertEqual(s['trap_error_m'],0)
        self.assertEqual(s['peak_abs_m'],2.)
        self.assertEqual(s['peak_time_s'],1.)
        self.assertEqual(s['peak_rel'],'')

    def test_times(self):
        for samples in [[(0,0,0)],[(1,0,1),(2,0,1)],[(0,0,0),(0,3,0)],[(0,0,0),(2,3,math.inf)]]:
            with self.assertRaises(ValueError):
                displacement(samples)

    def test_cartesian(self):
        weights = cell_weights([[0,1,3],[0,1,4],[0,1,3]],False)
        a = [0,1,0,0,0,0,1,0]
        w = [0,-3,0,0,0,0,1,0]
        v,z,u = moments(a,w,weights)
        self.assertEqual(v,8)
        self.assertEqual(z,13/8)
        self.assertEqual(u,0.)

    def test_cylinder(self):
        weights = cell_weights([[0,1,2],[0,12],[-3,-2,1]],True)
        # Two rings, each 3π in volume. The grid's y thickness cancels.
        v,z,u = moments([0,1,1,0],[0,-1,3,0],weights)
        self.assertAlmostEqual(v,6*math.pi)
        self.assertAlmostEqual(z,-1.5)
        self.assertAlmostEqual(u,1.)
        with self.assertRaises(ValueError):
            moments([0]*4,[0]*4,weights)
        with self.assertRaises(ValueError):
            moments([1]*3,[0]*4,weights)

    def test_snapshot_mismatch(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/'axes.json').write_text(json.dumps(dict(x=[0,1,2],y=[0,1],z=[0,1,2])))
            status = dict(steps=1,time=1,shape=[2,1,2],cells=4,frames=2,axisymmetric=False,
                          fluids=[{'id':'a'},{'id':'b'}])
            fields = FIELDS['lowspeed']
            rows = []
            for i in range(2):
                base = 'fields_%06d'%i
                metadata = dict(file=base+'.bin',axes='axes.json',dtype='<f4',layout='variable,k,j,i',
                                shape=[7,2,1,2],variables=list(fields),units=list(fields.values()),
                                fluids=['a','b'],time=i,step=i)
                (root/(base+'.json')).write_text(json.dumps(metadata))
                a = [1-i,0,i,0]
                planes = a+[1-v for v in a]+[0]*8+[1]*4+[0]*4+[1]*4
                (root/(base+'.bin')).write_bytes(struct.pack('<28f',*planes))
                rows.append(dict(time=i,volume1=1,centroid_z=.5+i,rise_speed=1))
            self.assertEqual(max(snapshots(root,status,rows).values()),0.)
            for key in ('time','volume1','centroid_z','rise_speed'):
                with self.assertRaises(ValueError):
                    snapshots(root,status,[rows[0],dict(rows[1],**{key:3})])
            planes[-1] = 0
            (root/(base+'.bin')).write_bytes(struct.pack('<28f',*planes))
            with self.assertRaises(ValueError):
                snapshots(root,status,rows)


if __name__=='__main__':
    unittest.main()
