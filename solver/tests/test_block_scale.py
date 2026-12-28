#!/usr/bin/env python3
"""Offline tests of block assembly checks, field comparisons and scoring."""
from contextlib import redirect_stderr, redirect_stdout
import csv
import io
import json
from pathlib import Path
import struct
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'tools'))
import block_scale as scale


def profile(alpha=.5, u=0., v=0., w=2., p=0., active=1.):
    return b''.join(struct.pack('<f', x)*scale.N**3 for x in (alpha, 1-alpha, u, v, w, p, active))


def synthetic_grid(base, parts):
    grid = base/f'grids/{parts**3}/spatial_cube/fine'
    grid.mkdir(parents=True)
    rows, names = scale.topology(parts)
    (grid/'grid.nmf').write_text('# map\n'+'\n'.join(rows)+'\n')
    n = scale.N//parts
    meta = dict(geometry='spatial_cube', level='fine', dimensions=3, kind='uniform',
                command=' '.join(['box','spatial_cube','fine',*scale.flags(parts)]),
                cells_total=scale.N**3, cells_per_block=[n**3]*parts**3, names=names)
    (grid/'grid.json').write_text(json.dumps(meta))
    with (grid/'grid.x').open('wb') as f:
        f.write(struct.pack('<i', parts**3))
        f.write(struct.pack('<iii', n+1, n+1, n+1)*parts**3)
        for bz in range(parts):
            for by in range(parts):
                for bx in range(parts):
                    for d in range(3):
                        for k in range(n+1):
                            for j in range(n+1):
                                for i in range(n+1):
                                    coordinate = (bx*n+i, by*n+j, bz*n+k)[d]/scale.N
                                    f.write(struct.pack('<d', coordinate))
    return grid


class BlockScale(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name)
        self.left, self.right = self.base/'many', self.base/'one'
        self.left.mkdir()
        self.right.mkdir()

    def test_plans_and_topology(self):
        self.assertEqual(list(scale.design(False)), [('cpu', 10), ('cpu', 1)])
        self.assertEqual(list(scale.design(True)), [('cpu', 10), ('gpu', 10), ('gpu', 1)])
        self.assertIn('--cells 40 40 40 --blocks 10 10 10', ' '.join(scale.flags(10)))
        rows, names = scale.topology(10)
        self.assertEqual(rows[1000], '1000 17 17 17')
        self.assertEqual(len(names), 400)
        self.assertEqual(sum(s.startswith('ONE_TO_ONE') for s in rows), 2700)
        self.assertEqual(sum(s.startswith('PERIODIC') for s in rows), 100)
        self.assertIn('PERIODIC 1 1 1 17 1 17 901 2 1 17 1 17 FALSE', rows)
        self.assertIn('ONE_TO_ONE 1 6 1 17 1 17 11 5 1 17 1 17 FALSE', rows)
        single, sides = scale.topology(1)
        self.assertIn('PERIODIC 1 1 1 161 1 161 1 2 1 161 1 161 FALSE', single)
        self.assertEqual(sides, ['left', 'right', 'front', 'back'])

    @patch.object(scale, 'N', 8)
    def test_grid_and_archive_damage(self):
        for parts in (1, 2):
            grid = synthetic_grid(self.base, parts)
            self.assertEqual(scale.grid_for(self.base, parts, False), grid)
        nmf = grid/'grid.nmf'
        contents = nmf.read_text()
        nmf.write_text(contents.replace('ONE_TO_ONE 1 4', 'ONE_TO_ONE 1 3'))
        with self.assertRaisesRegex(ValueError, 'block map'):
            scale.grid_for(self.base, 2, False)
        nmf.write_text(contents)
        with (grid/'grid.x').open('r+b') as f:
            f.seek(-8, 2)
            f.write(struct.pack('<d', .25))
        with self.assertRaisesRegex(ValueError, 'axis 2'):
            scale.grid_for(self.base, 2, False)

    def test_bytes_at_all_times(self):
        for folder in (self.left, self.right):
            for i in range(5):
                (folder/f'fields_{i:06d}.bin').write_bytes(bytes([i]))
                (folder/f'fields_{i:06d}.json').write_text('{}')
            (folder/'axes.json').write_text('{}')
            (folder/'history.csv').write_text('1,0.5\n')
        self.assertTrue(all(r['passed'] for r in scale.block_checks(self.left, self.right)))
        (self.right/'fields_000002.bin').write_bytes(b'bad')
        (self.right/'history.csv').write_text('1,0.50\n')
        checks = {r['metric']:r for r in scale.block_checks(self.left, self.right)}
        self.assertTrue(checks['changed_final_field']['passed'])
        self.assertEqual(checks['changed_fields']['detail'], '2')
        self.assertFalse(checks['changed_history']['passed'])
        for i, folder in enumerate((self.left, self.right)):
            (folder/'fields_000004.bin').write_bytes(bytes(1<<20)+bytes([i]))
        self.assertFalse(scale.block_checks(self.left, self.right)[0]['passed'])

    @patch.object(scale, 'N', 2)
    def test_cellwise_backend_errors(self):
        for i in range(5):
            for folder in (self.left, self.right):
                (folder/f'fields_{i:06d}.bin').write_bytes(profile())
        (self.right/'fields_000003.bin').write_bytes(profile(.375, .03, -.04))
        rows = scale.backend_checks(self.left, self.right, 10., 10.+.03*scale.spatial.JUMP)
        self.assertEqual(rows[0]['value'], 0.)
        self.assertAlmostEqual(rows[1]['value'], .25)
        self.assertAlmostEqual(rows[2]['value'], .025)
        self.assertAlmostEqual(rows[3]['value'], .03)
        self.assertEqual([r['passed'] for r in rows], [True, False, False, False])

    @patch.object(scale, 'N', 2)
    def test_bad_frame(self):
        raw = self.base/'frame.bin'
        raw.write_bytes(profile())
        scale.check_frame(raw, .5)
        with self.assertRaisesRegex(ValueError, 'volume|history'):
            scale.check_frame(raw, .49)
        for bad in (profile(p=float('nan')), profile(active=0.)):
            raw.write_bytes(bad)
            with self.assertRaises(ValueError):
                scale.check_frame(raw, .5)

    def test_memory_units(self):
        text = '  5242880  maximum resident set size\n  3145728  peak memory footprint\n'
        self.assertEqual(scale.memory(text, 'darwin'), dict(max_rss_MiB=5., peak_footprint_MiB=3.))
        text = '  5120 maximum resident set size KiB\n'
        self.assertEqual(scale.memory(text, 'linux'), dict(max_rss_MiB=5., peak_footprint_MiB=''))
        with self.assertRaises(ValueError):
            scale.memory(text, 'darwin')
        self.assertEqual(scale.memory('', '')['max_rss_MiB'], '')

    def test_spatial_fine_level(self):
        s = scale.spatial
        state = dict(time=.25, frames=5, axisymmetric=False, sigma=1, steps=1, initial_volume1=s.VOLUME,
                     max_abs_balance1=0, alpha_min=0, alpha_max=1, peak_pressure_residual=0, pressure_misses=0)
        history = [dict(time=t, dt=t, max_speed=2, rise_speed=2, centroid_z=.25+2*t, max_divergence=0,
                        pressure1=s.JUMP, pressure2=0.) for t in (0., .25)]
        diag = dict(mid_L1=0., final_L1=.029, mirror_z=0., mirror_xy=0., exchange_xy=0., max_du_over_U=.02)
        with patch.object(s, 'checked_run', return_value=state) as checked, \
             patch.object(s, 'field_errors', return_value=diag), patch.object(s, 'full_history', return_value=history), \
             redirect_stdout(io.StringIO()):
            for n in (128, 160):
                result = s.evaluate(self.left, n, 'cube', 'capillary', 'cpu', 1000, scale.CASE)
                self.assertTrue(result['passed'])
                self.assertEqual(checked.call_args.kwargs['level'], 'fine')
            diag['final_L1'] = .031
            self.assertFalse(s.evaluate(self.left, 160, 'cube', 'capillary', 'cpu', 1000, scale.CASE)['passed'])

    @patch.object(scale, 'N', 32)
    def test_synthetic_archive(self):
        # Compact translating voxel body with exactly the prescribed total volume.
        s, n, folder = scale.spatial, scale.N, self.left
        def save(name, obj):
            (folder/name).write_text(json.dumps(obj))
        case = scale.read_json(scale.CASE)
        save('case.json', case)
        save('axes.json', {k:[i/n for i in range(n+1)] for k in 'xyz'})
        fluids = [dict(id=k, mu_model='case constant', **case['overrides'][k]) for k in case['fluids']]
        save('status.json', dict(status='complete', name=case['name'], mode='lowspeed', device='cpu',
            precision='double', geometry=case['grid'], kind='uniform', level='coarse', shape=[n]*3, cells=n**3,
            blocks=1, time=.25, T=case['T'], p_abs=101325., sigma=1., axisymmetric=False, transport_only=False,
            closed=True, frames=5, steps=40, fluids=fluids, wall_seconds=4., initial_volume1=s.VOLUME,
            balance1=0., max_abs_balance1=0., alpha_min=0., alpha_max=1., peak_pressure_residual=2e-9,
            pressure_misses=1, pressure_refinements=0, peak_viscous_residual=0., viscous_misses=0))
        folder.with_suffix('.timing.json').write_text(json.dumps(dict(run=folder.name, process_s=4.5)))
        history = []
        for i in range(41):
            history.append(dict(step=i, time=i/160, dt=1/160 if i else 0, volume1=s.VOLUME, balance1=0.,
                pressure_iterations=2 if i else 0, pressure_residual=2e-9 if i == 1 else 0., max_divergence=0.,
                viscous_iterations=0, viscous_residual=0., centroid_z=.25+i/80, rise_speed=2., max_speed=2.,
                pressure1=s.JUMP if i else 0., pressure2=0.))
        path = folder/'history.csv'
        with path.open('w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=list(history[0]))
            writer.writeheader()
            writer.writerows(history)
        fields = scale.FIELDS['lowspeed']
        shell = (s.VOLUME*n**3-8**3)/(10**3-8**3)
        for j in range(5):
            name = f'fields_{j:06d}'
            save(name+'.json', dict(file=name+'.bin', time=j/16, step=j*10, axes='axes.json', dtype='<f4',
                 layout='variable,k,j,i', shape=[7,n,n,n], variables=list(fields), units=list(fields.values()),
                 fluids=case['fluids']))
            a = [0.]*n**3
            for k in range(10):
                for y in range(10):
                    for x in range(10):
                        idx = ((k+3+j*4)*n+11+y)*n+11+x
                        a[idx] = shell if min(x,y,k)==0 or max(x,y,k)==9 else 1.
            with (folder/(name+'.bin')).open('wb') as f:
                for col in (a, [1-v for v in a], [0.]*n**3, [0.]*n**3, [2.]*n**3,
                            [s.JUMP*v if j else 0. for v in a], [1.]*n**3):
                    f.write(struct.pack(f'<{n**3}f', *col))
        with redirect_stdout(io.StringIO()):
            row = scale.evaluate(folder, 'cpu', 1, '')
        self.assertTrue(row['spatial_passed'])
        self.assertFalse(row['passed'])  # One pressure tolerance miss.
        self.assertEqual((row['pressure_iterations'], row['mean_step_ms'], row['process_s']), (80, 100., 4.5))
        path.write_text('\n'.join(path.read_text().splitlines()[:-1]))
        with self.assertRaisesRegex(ValueError, 'incomplete history'):
            scale.evaluate(folder, 'cpu', 1, '')

    def test_archive_cli_and_failed_check(self):
        (self.left/'plan.json').write_text('{"metal":true,"timer":"darwin"}')
        target = self.base/'summary'
        args = ['--read', str(self.left), '--results', str(target)]
        with patch.object(scale, 'study', return_value=([dict(passed=True)], [dict(passed=False)])) as score, \
             redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
            for bad in (['--out', str(self.left)], args[:2], args+['--measure'],
                        args[:3]+[str(self.left/'inside')]):
                with self.assertRaises(SystemExit):
                    scale.main(bad)
            score.assert_not_called()
            self.assertEqual(scale.main(args), 1)
            score.assert_called_once_with(self.left.resolve(), True, 'darwin', False)
            self.assertEqual((target/'block_scale_checks.csv').read_text(), 'passed\nFalse\n')
            with self.assertRaises(SystemExit):
                scale.main(args)


if __name__ == '__main__':
    unittest.main()
