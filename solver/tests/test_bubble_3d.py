"""Check the no-slip bubble inputs, comparator and actual box-generator map."""
import copy
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'solver/tools'))
import bubble_3d as b


class Rise(unittest.TestCase):
    def test_devices_and_halving(self):
        n,device,case = b.spec('medium',True)
        self.assertEqual((n,device),(48,'gpu'))
        self.assertEqual(b.spec('half',True)[2]['dt_max']*2,case['dt_max'])
        self.assertEqual(b.spec('coarse',False),b.spec('cpu',True))
        self.assertEqual(case['initial']['shapes'][0]['center'], [.5,.5,.5])
        self.assertEqual(case['gravity'],[0,0,-.98])
        self.assertFalse(case.get('axisymmetric',False))

    def test_peak_uses_every_step(self):
        fixed, maxima = b.references()
        peak = maxima['GNZ_ALEn_SP']
        rows = [dict(centroid_z=.5,rise_speed=0,time=0),
                dict(time=peak['peak_time_s'],rise_speed=peak['peak_m_s']),
                dict(time=1,rise_speed=fixed[1]['speed_m_s']),
                dict(time=3,rise_speed=fixed[3]['speed_m_s'],centroid_z=peak['final_z_m'])]
        frames = [dict(step=i,time_s=t,initial_area_ratio=r['sphericity'],height_D=r['height_D'],
                       width_x_D=r['width_D'],width_y_D=r['width_D'])
                  for i,(t,r) in enumerate(sorted(fixed.items()),2)]
        result = b.metrics(rows,frames)
        self.assertTrue(result['reference_pass'])
        self.assertFalse(result['timing_review'])
        self.assertAlmostEqual(result['rise_m'],.968)
        self.assertAlmostEqual(result['peak_m_s'],.3603)
        self.assertAlmostEqual(result['area_ratio_error_1'],0.)
        rows[1]['time'] = .70
        self.assertTrue(b.metrics(rows,frames)['timing_review'])
        for i,k,wrong in [(1,'rise_speed',.38),(2,'rise_speed',.335),(3,'rise_speed',.37),
                          (3,'centroid_z',1.57)]:
            changed = copy.deepcopy(rows)
            changed[i][k] = wrong
            self.assertFalse(b.metrics(changed,frames)['reference_pass'],(i,k))

    def test_grid_step_and_device(self):
        items = [dict(variant=k,speed_1_m_s=.36,speed_3_m_s=.35,rise_m=.968) for k in b.SIZES]
        self.assertEqual([r['passed'] for r in b.comparisons(items)],[True]*4)
        items[1]['speed_1_m_s'] *= 1.015
        items[-1]['rise_m'] *= .99
        self.assertEqual([r['passed'] for r in b.comparisons(items)],[True,False,False,False])

    def test_slip_side_and_join_rejected(self):
        with tempfile.TemporaryDirectory() as root:
            b.invoke('mesh/bin/box','bubble_3d','coarse',root,*b.recipe(32))
            grid = Path(root)/'bubble_3d/coarse'
            b.study_grid(grid,32)
            nmf = grid/'grid.nmf'
            good = nmf.read_text()
            for a,c in [('WALL','SLIP_WALL'), ('FALSE','TRUE')]:
                nmf.write_text(good.replace(a,c,1))
                with self.assertRaisesRegex(ValueError,'wall type'):
                    b.study_grid(grid,32)


if __name__ == '__main__':
    unittest.main()
