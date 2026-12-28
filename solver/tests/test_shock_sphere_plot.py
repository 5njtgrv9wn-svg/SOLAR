#!/usr/bin/env python3
"""Offline fixtures for the shock-sphere comparison graphic."""
import base64
import io
import math
from pathlib import Path
import struct
import sys
import unittest
from unittest.mock import Mock, patch
from xml.etree import ElementTree as ET
import zlib

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
import shock_sphere_plot as plot


def section(index, n=24):
    """One synthetic near-axis section. Unused planes have distinct sentinel values."""
    m = n//4
    axes = dict(x=[-.105+.18*i/n for i in range(n+1)], y=[.0445*i/m for i in range(m+1)])
    axes['z'] = axes['y']
    alpha, pressure = [], []
    for j in range(m):
        y = (j+.5)*.0445/m
        for i in range(n):
            x = -.105+(i+.5)*.18/n
            r = math.hypot(x+.003*index,y)
            alpha.append(.94904*max(0,min(1,.5+(.0225-r)/.004)))
            pressure.append(101325 if x < .0375-.013*index else 167820)
    raw = Mock()
    data = bytearray()
    for key in plot.FIELDS['compressible']:
        values = {'alpha1':alpha,'p':pressure}.get(key,[0.]*(n*m))
        data.extend(struct.pack(f'<{n*m}f',*values))
        data.extend(bytes(4*n*m*(m-1)))
    raw.open.return_value = io.BytesIO(data)
    with patch.object(plot,'frame_info',return_value=(raw,index*30e-6,index)):
        return plot.section(None,dict(shape=[n,m,m]),axes,index)


def series(metal=True):
    runs = []
    for j,(tag,level,device) in enumerate(plot.study.design(metal)):
        nx,ny,nz = plot.study.SHAPES[level]
        info = dict(series=tag,nx=nx,ny=ny,nz=nz,device=device,precision='double' if device=='cpu' else 'single',
                    impact_us=34.9,issues=['parity_speed'] if tag=='metal' else [])
        fits = {}
        for i,(feature,target,start,end) in enumerate((('incident',420,-30,-5),('refracted',960,8,36),
                                 ('upstream',190,8,70),('transmitted',365,78,128))):
            v = target*(1+.03*(i-1)-j*.012)
            fits[feature] = dict(target_m_s=target,tolerance_m_s=target/10,
                                 level25_m_s=v+12,speed_m_s=v,level75_m_s=v-7,
                                 start_us=start,end_us=end,issues='')
        if j == 0:
            fits['upstream'].update(level25_m_s=245,issues='outside experimental band / position residual exceeds distance uncertainty')
            fits['transmitted'].update(level25_m_s='',speed_m_s='',level75_m_s='',
                                        issues='insufficient time coverage / unresolved front or ambiguous interface')
        runs.append((info,fits))
    return runs


def image_data(payload):
    data = base64.b64decode(payload)
    width,height = struct.unpack('>II', data[16:24])
    i = data.index(b'IDAT')
    length, = struct.unpack('>I',data[i-4:i])
    raw = zlib.decompress(data[i+4:i+4+length])
    lines = []
    stride = 3*width+1
    for j in range(height):
        row = bytearray(raw[j*stride+1:(j+1)*stride])
        for k in range(3,len(row)):
            row[k] = (row[k]+row[k-3])&255
        lines.append(bytes(row))
    return lines


class TestSpherePlot(unittest.TestCase):
    def test_plane_orientation_and_crop(self):
        panel = section(0)
        self.assertTrue(panel['edges'])
        self.assertEqual(panel['time'],0.)
        lines = image_data(panel['helium'])
        self.assertEqual(len(lines),12)
        self.assertEqual(len(lines[0]),18*3)
        self.assertEqual(lines,lines[::-1])
        self.assertEqual(lines[0][:3],plot.rgb(0,plot.HELIUM))
        self.assertEqual(lines[5][30:33],plot.rgb(.94904,plot.HELIUM))
        pressure = image_data(panel['pressure'])
        self.assertEqual(pressure[0][:3],plot.rgb(101.325,plot.PRESSURE))
        self.assertEqual(pressure[0][-3:],plot.rgb(167.82,plot.PRESSURE))

    def test_failed_and_missing_tracks(self):
        runs = series()
        high,issue = plot.measurement(runs[0][1]['upstream'])
        for actual, expected in zip(high,(188.7,195.7,245.)):
            self.assertAlmostEqual(actual,expected)
        self.assertEqual(issue,'Band + Residual')
        self.assertGreater(3*plot.extent(runs),100*(245/190-1))
        row = runs[0][1]['transmitted']
        self.assertEqual(plot.measurement(row),(None,'Sparse + No track'))
        with self.assertRaises(ValueError):
            plot.measurement(dict(row,issues=''))
        with self.assertRaises(ValueError):
            plot.measurement(dict(row,speed_m_s=365))

    def test_standalone_figure(self):
        panels = [section(i) for i in (0,2,4,6)]
        for metal in (False,True):
            svg = plot.figure(series(metal),panels,.0445/60*500)
            root = ET.fromstring(svg)
            images = root.findall('.//{*}image')
            self.assertEqual(len(images),8)
            self.assertTrue(all(i.attrib['href'].startswith('data:image/png;base64,') for i in images))
            self.assertIn('Band + Residual',svg)
            self.assertIn('Sparse + No track',svg)
            self.assertIn('2 of 16 fits flagged' if metal else '2 of 12 fits flagged',svg)
            self.assertIn('−34.9 μs',svg)
            self.assertIn('+145.1 μs',svg)
            self.assertIn('z = 0.371 mm',svg)
            self.assertEqual('Metal' in svg,metal)
            self.assertEqual('failed numerical checks' in svg,metal)
            self.assertNotIn('<script',svg)
            self.assertEqual(svg.count('Unresolved'),1)
            with self.assertRaises(ValueError):
                plot.figure(series(metal),panels[:3],0)


if __name__ == '__main__':
    unittest.main()
