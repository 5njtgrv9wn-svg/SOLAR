#!/usr/bin/env python3
"""Exercise the VTK CLI and decode the exported data without a VTK installation."""
import base64
import json
import math
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET


ROOT = Path(__file__).resolve().parents[2]
TOOL = ROOT / 'solver/tools/vtk.py'
TIMES = [0, 2.5e-6, 3.625e-5]


def write_json(path, data):
    path.write_text(json.dumps(data), encoding='utf-8')


def fixture(run, shape, mode='lowspeed', axisymmetric=False):
    nx, ny, nz = shape
    run.mkdir()
    axes = {'x': [i*i/16 for i in range(nx+1)], 'y': [2*j for j in range(ny+1)],
            'z': [k*k/4-1 for k in range(nz+1)]}
    write_json(run / 'axes.json', axes)
    names = ['alpha1', 'alpha2', 'u', 'v', 'w', 'p', 'active']
    units = ['1', '1', 'm/s', 'm/s', 'm/s', 'Pa', '1']
    if mode == 'compressible':
        names.extend(['m1', 'm2', 'E', 'rho'])
        units.extend(['kg/m3', 'kg/m3', 'J/m3', 'kg/m3'])
    cells = [(i, j, k) for k in range(nz) for j in range(ny) for i in range(nx)]
    mask = [int(mode == 'compressible' or i != 1 or k != 0) for i, j, k in cells]
    status = dict(status='complete', mode=mode, shape=shape, steps=12, time=TIMES[-1],
                  cells=sum(mask), frames=len(TIMES), fluids=[{'id': 'water'}, {'id': 'air'}])
    if mode == 'lowspeed':
        status['axisymmetric'] = axisymmetric
    write_json(run / 'status.json', status)
    for frame, time in enumerate(TIMES):
        raw = run / f'fields_{frame:06d}.bin'
        md = dict(time=time, step=6*frame, file=raw.name, axes='axes.json', dtype='<f4',
                  layout='variable,k,j,i', shape=[len(names), nz, ny, nx], variables=names,
                  units=units, fluids=['water', 'air'])
        write_json(raw.with_suffix('.json'), md)
        with raw.open('wb') as stream:
            for index, name in enumerate(names):
                values = mask if name == 'active' else [
                    active * (1000*frame + 100*index + 10*k + 3*j + i + 0.25)
                    for active, (i, j, k) in zip(mask, cells)]
                stream.write(struct.pack(f'<{len(cells)}f', *values))
    return axes


class ExportTests(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory(dir=ROOT)
        self.addCleanup(work.cleanup)
        self.run_dir = Path(work.name) / 'input'
        self.out = Path(work.name) / 'output'

    def cli(self, *args, error=None):
        result = subprocess.run([sys.executable, TOOL, self.run_dir, '--out', self.out, *args],
                                text=True, capture_output=True)
        if error is None:
            self.assertEqual(result.returncode, 0, result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(error, result.stderr)
            self.assertNotIn('Traceback', result.stderr)

    def decode(self, element, kind, count, components=1):
        self.assertEqual(element.get('format'), 'binary')
        self.assertEqual(element.get('type'), kind)
        self.assertEqual(int(element.get('NumberOfComponents', '1')), components)
        data = base64.b64decode(element.text, validate=True)
        self.assertEqual(int.from_bytes(data[:8], 'little'), len(data)-8)
        code = {'Float32': 'f', 'Float64': 'd', 'UInt8': 'B'}[kind]
        return struct.unpack(f'<{count*components}{code}', data[8:])

    def verify_grid(self, frame, coords, axisymmetric):
        name = f'fields_{frame:06d}'
        md = json.loads((self.run_dir / f'{name}.json').read_text())
        n = math.prod(md['shape'][1:])
        root = ET.parse(self.out / f'{name}.vtr').getroot()
        self.assertEqual(root.get('type'), 'RectilinearGrid')
        self.assertEqual(root.get('byte_order'), 'LittleEndian')
        self.assertEqual(root.get('header_type'), 'UInt64')
        grid = root.find('RectilinearGrid')
        attrs = {a.get('Name'): float(a.text) for a in grid.findall('FieldData/DataArray')}
        self.assertEqual(attrs, dict(TimeValue=TIMES[frame], Step=6*frame, Axisymmetric=axisymmetric))
        piece = grid.find('Piece')
        extent = ' '.join(f'0 {len(line)-1}' for line in coords)
        self.assertEqual(grid.get('WholeExtent'), extent)
        self.assertEqual(piece.get('Extent'), extent)
        lines = piece.findall('Coordinates/DataArray')
        self.assertEqual(len(lines), 3)
        for line, expected in zip(lines, coords):
            self.assertEqual(self.decode(line, 'Float64', len(expected)), tuple(expected))
        cells = piece.find('CellData')
        self.assertEqual(cells.get('Vectors'), 'velocity')
        self.assertEqual(cells.get('Scalars'), 'alpha1')
        arrays = {a.get('Name'): a for a in cells.findall('DataArray')}
        self.assertEqual(set(arrays), set(md['variables']) | {'velocity', 'vtkGhostType'})
        source = {}
        with (self.run_dir / md['file']).open('rb') as stream:
            for key in md['variables']:
                source[key] = struct.unpack(f'<{n}f', stream.read(4*n))
                self.assertEqual(self.decode(arrays[key], 'Float32', n), source[key])
        vectors = self.decode(arrays['velocity'], 'Float32', n, 3)
        for d, key in enumerate('uvw'):
            self.assertEqual(vectors[d::3], source[key])
        ghosts = tuple(0 if a else 32 for a in source['active'])
        self.assertEqual(self.decode(arrays['vtkGhostType'], 'UInt8', n), ghosts)

    def test_3d_masked_all_frames(self):
        axes = fixture(self.run_dir, [3, 2, 4])
        self.cli()
        series = ET.parse(self.out / 'solar.pvd').getroot()
        self.assertEqual(series.get('type'), 'Collection')
        entries = series.findall('Collection/DataSet')
        self.assertEqual([float(e.get('timestep')) for e in entries], TIMES)
        for i, item in enumerate(entries):
            self.assertEqual(item.get('file'), f'fields_{i:06d}.vtr')
            self.verify_grid(i, list(axes.values()), False)

    def test_tube_selected_frames(self):
        axes = fixture(self.run_dir, [7, 1, 1], 'compressible')
        self.cli('--frames', '2', '0', '2')
        files = ET.parse(self.out / 'solar.pvd').findall('Collection/DataSet')
        self.assertEqual([float(e.get('timestep')) for e in files], [TIMES[0], TIMES[2]])
        self.assertFalse((self.out / 'fields_000001.vtr').exists())
        for i in (0, 2):
            self.verify_grid(i, [axes['x'], [1], [-0.875]], False)

    def test_planar_compressible_across_blocks(self):
        axes = fixture(self.run_dir, [257, 1, 257], 'compressible')
        self.cli('--frames', '1')
        self.verify_grid(1, [axes['x'], [1], axes['z']], False)

    def test_axisymmetric_masked(self):
        axes = fixture(self.run_dir, [3, 1, 4], axisymmetric=True)
        self.cli('--frames', '2')
        self.verify_grid(2, [axes['x'], [0], axes['z']], True)

    def test_no_overwrite(self):
        fixture(self.run_dir, [2, 1, 3])
        self.cli('--frames', '2')
        before = {path.name: path.read_bytes() for path in self.out.iterdir()}
        self.cli(error='new output directory')
        self.assertEqual({path.name: path.read_bytes() for path in self.out.iterdir()}, before)

    def test_bad_inputs_leave_no_series(self):
        fixture(self.run_dir, [2, 1, 3])
        self.cli('--frames', '3', error='outside this run')
        path = self.run_dir / 'fields_000001.json'
        md = json.loads(path.read_text())
        for change, error in [({'time': 0}, 'non-increasing'), ({'file': '../bad'}, 'metadata'),
                              ({'dtype': '>f4'}, 'metadata'), ({'shape': [7, 2, 1, 3]}, 'metadata')]:
            write_json(path, {**md, **change})
            self.cli(error=error)
            self.assertFalse(self.out.exists())
        write_json(path, md)
        raw = path.with_suffix('.bin')
        data = raw.read_bytes()
        for corrupt, error in [(data[:-1], 'byte count'), (struct.pack('<f', math.nan)+data[4:], 'nonfinite'),
                               (data[:-4]+struct.pack('<f', .5), 'active mask')]:
            raw.write_bytes(corrupt)
            self.cli(error=error)
            self.assertFalse(self.out.exists())
        raw.write_bytes(data)
        write_json(self.run_dir / 'axes.json', dict(x=[0, 1, 1], y=[0, 1], z=[0, 1, 2, 3]))
        self.cli(error='invalid x axis')
        self.assertFalse(self.out.exists())


if __name__ == '__main__':
    unittest.main()
