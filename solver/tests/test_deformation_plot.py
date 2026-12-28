#!/usr/bin/env python3
"""Offline checks of the deformation graphic with synthetic sections and scores."""
import base64
import contextlib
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
import deformation_plot as plot


def planes(n):
    """Three distinct synthetic fields in physical coordinates on the diagonal."""
    initial,mid,final = [],[],[]
    def fraction(distance):
        return min(1,max(0,.5-n*distance))
    for j in range(n):
        s = math.sqrt(2)*((j+.5)/n-.35)
        a,b,c = [],[],[]
        for i in range(n):
            x = (i+.5)/n-.35
            a.append(fraction(math.hypot(x,s)-.15))
            b.append(fraction(math.hypot((x-.15-.17*math.sin(6*s))*5,s-.2)-.42))
            c.append(fraction(math.hypot(x-.004*math.sin(41*s),s)-.15))
        initial.append(a)
        mid.append(b)
        final.append(c)
    return initial,mid,final


def series(metal=True):
    rows = []
    for tag,n,device in plot.study.design(metal):
        e = .012*(32/n)**1.7
        row = dict(series=tag,n=n,device=device,precision='single' if device=='gpu' else 'double',
                   dt=1/(8*n),E1=e,E2=e/plot.study.VOLUME,order=1.7 if n>32 else '',
                   peak_drift=1.12e-7 if device=='gpu' else 5.46e-15,
                   mid_components20=1,mid_components50=12,mid_below20=.05,mid_below50=.26,
                   cpu_mid=2.12e-5,cpu_final=.00256,issues='')
        rows.append(row)
    return rows


def image_rows(payload):
    """Read the RGB PNG with Sub filtering produced by shock_plots.rgb_image."""
    data = base64.b64decode(payload)
    width,height = struct.unpack('>II',data[16:24])
    i = data.index(b'IDAT')
    length, = struct.unpack('>I',data[i-4:i])
    pixels = zlib.decompress(data[i+4:i+4+length])
    stride = width*3+1
    rows = []
    for j in range(height):
        row = bytearray(pixels[stride*j+1:stride*(j+1)])
        for i in range(3,len(row)):
            row[i] = (row[i]+row[i-3])&255
        rows.append(bytes(row))
    return rows


class TestDeformationPlot(unittest.TestCase):
    def test_depth_includes_off_plane_cells(self):
        n = 8
        data = [0.]*n**3
        data[(7*n+4)*n+1] = .25
        data[(2*n+4)*n+1] = .75
        data[(2*n+5)*n+3] = 1
        def read():
            return plot.water_depth(io.BytesIO(struct.pack(f'<{n**3}f',*data)),n)
        depth = read()
        self.assertEqual(depth[4][1],1/n)
        self.assertEqual(depth[5][3],1/n)
        self.assertEqual(math.fsum(map(sum,depth)),2/n)
        data[0] = float("nan")
        self.assertRaises(ValueError,read)

    def test_depth_views(self):
        field = planes(16)[0]
        root = ET.fromstring(plot.depth_figure(series()[-1], [(i*3/8,field) for i in range(9)]))
        images = root.findall('.//{*}image')
        self.assertEqual(len(images),9)
        for image in images:
            self.assertEqual(image.attrib['width'],image.attrib['height'])

    def test_diagonal_not_projection(self):
        # All off-plane cells are invalid sentinels. Each diagonal row is distinct.
        n = 8
        data = [-1.]*n**3
        for j in range(n):
            for i in range(n):
                data[(j*n+j)*n+i] = (n*j+i)/(n*n)
        stream = io.BytesIO(struct.pack(f'<{n**3}f',*data))
        results = plot.diagonal(stream,n)
        for j,row in enumerate(results):
            self.assertEqual(list(row),[(n*j+i)/64 for i in range(n)])
        data[0] = math.nan
        with self.assertRaises(ValueError):
            plot.diagonal(io.BytesIO(struct.pack(f'<{n**3}f',*data)),n)

    def test_full_and_zoom_orientation(self):
        sample = [[(8*j+i)/64 for i in range(8)] for j in range(8)]
        for zoom,lo,hi in ((False,0,8),(True,1,5)):
            lines = image_rows(plot.pixels(sample,zoom,plot.WATER))
            self.assertEqual(lines[0][:3],plot.rgb(sample[hi-1][lo],plot.WATER))
            self.assertEqual(lines[-1][-3:],plot.rgb(sample[lo][hi-1],plot.WATER))

    def test_physical_scale_and_signed_error(self):
        rows = series(False)
        n = rows[-1]['n']
        initial,mid,final = planes(n)
        initial[n//8][n//8],final[n//8][n//8] = 1.,0.
        initial[5*n//8-1][5*n//8-1],final[5*n//8-1][5*n//8-1] = 0.,1.
        root = ET.fromstring(plot.figure(rows,(initial,mid,final)))
        images = root.findall('.//{*}image')
        self.assertEqual(len(images),3)
        for img in images:
            self.assertEqual(img.attrib['preserveAspectRatio'],'none')
            self.assertAlmostEqual(float(img.attrib['height'])/float(img.attrib['width']),math.sqrt(2))
            self.assertTrue(img.attrib['href'].startswith('data:image/png;base64,'))
        edges = root.findall('.//{*}circle[@stroke-dasharray]')
        for i,scale in enumerate((1,2)):
            edge = edges[2*i].attrib
            x,y = (float(images[i].attrib[k]) for k in ('x','y'))
            d = (.35-(.125 if i else 0))*scale*plot.W
            self.assertAlmostEqual(float(edge['cx']),x+d,places=3)
            self.assertAlmostEqual(float(edge['cy']),y+plot.H-math.sqrt(2)*d,places=3)
            self.assertAlmostEqual(float(edge['r']),.15*scale*plot.W)
        change = image_rows(images[2].attrib['href'].split(',')[1])
        self.assertEqual(change[0][-3:],plot.rgb(1,plot.CHANGE))
        self.assertEqual(change[-1][:3],plot.rgb(-1,plot.CHANGE))

    def test_cpu_and_metal(self):
        for metal in (False,True):
            rows = series(metal)
            panels = planes(rows[-1]['n'])
            if metal:
                rows[0]['issues'] = 'bounds / peak_budget'
            svg = plot.figure(rows,panels)
            self.assertIn('32³ CPU–Metal comparison' if metal else 'CPU double only',svg)
            self.assertIn('128³ cells' if metal else '96³ cells',svg)
            self.assertEqual('Metal' in svg,metal)
            self.assertIn('bounds / peak budget' if metal else 'All study checks passed',svg)
            self.assertNotIn('<script',svg)
            self.assertIn('C ≥ 0.50',svg)
            self.assertIn('26.00%',svg)
            for row in rows:
                self.assertIn(f"{1000*row['dt']:.4f}",svg)
            with self.assertRaises(ValueError):
                plot.figure(rows[1:],panels)
            with self.assertRaises(ValueError):
                plot.figure(rows,panels[:2])

    def test_log_scales_and_independent_series(self):
        rows = series()
        rows[0]['E1'] = .009  # The coarse CPU repeat must have no effect on the Metal line.
        fig = plot.Figure('test','',100)
        with patch.object(plot,'symbol') as marks:
            plot.trend(fig,rows)
        points = {key: [(x,y) for (_,name,x,y),_ in marks.call_args_list if name == key and y > 850]
                  for key in ('solar','cifani','owkes')}
        solar = points['solar']
        self.assertEqual(len(solar),4)
        for j in (0,1):
            for i,n in enumerate((32,64,96,128)):
                self.assertAlmostEqual((solar[i][j]-solar[0][j])/(solar[1][j]-solar[0][j]),math.log2(n/32))
        for key in ('cifani','owkes'):
            self.assertEqual([x for x,_ in points[key]],[solar[i][0] for i in (0,1,3)])
        rows[2]['E1'] = 0
        with patch.object(fig,'path') as lines:
            plot.trend(fig,rows)
        self.assertEqual(sum(call.args[1]==plot.FINE for call in lines.call_args_list),1)
        self.assertIn('zero omitted',''.join(fig.parts))

    def test_frame_times(self):
        folder = Mock()
        folder.__truediv__ = Mock(return_value=folder)
        folder.read_text.return_value = '{"shape":[8,8,8]}'
        fields = []
        for i in (0,4,8):
            raw = Mock()
            raw.open.return_value = io.BytesIO(struct.pack('<512f',*([i/8]*512)))
            fields.append((raw,i*3/8,i*24))
        with patch.object(plot,'frame_info',side_effect=fields):
            self.assertEqual([p[0][0] for p in plot.sections(folder,8)],[0,.5,1])
        with patch.object(plot,'frame_info',return_value=fields[1]),self.assertRaises(ValueError):
            plot.sections(folder,8)

    def test_raw_study_rescored(self):
        for metal in (False,True):
            base = Mock()
            base.__truediv__ = Mock(return_value=base)
            base.is_dir.return_value = metal
            rows = series(metal)
            cpu,repeat = object(),object()
            def assessment(base,tag,n,device):
                fields = (cpu if device=='cpu' else repeat) if n==32 else None
                return next(r for r in rows if r['series']==tag), [], fields
            with patch.object(plot.study,'assess',side_effect=assessment), \
                 patch.object(plot.study,'checks') as checks, patch.object(plot,'sections') as sections:
                result,_ = plot.read_batch(base)
                self.assertEqual(result,rows)
                self.assertEqual(checks.call_count,len(rows))
                self.assertEqual(checks.call_args.args[1:4],(rows[-2],rows[int(metal)],cpu))
                if metal:
                    self.assertIs(checks.call_args_list[1].args[-1],repeat)
                sections.assert_called_once_with(base,rows[-1]['n'])

    def test_no_overwrite(self):
        with patch.object(sys,'argv',['deformation_plot.py','--read','input','--out','existing.svg']), \
             patch.object(Path,'exists',return_value=True),patch.object(plot,'read_batch') as build, \
             contextlib.redirect_stderr(io.StringIO()),self.assertRaises(SystemExit):
            plot.main()
        build.assert_not_called()

    def test_cli(self):
        with patch.object(sys,'argv',['deformation_plot.py','--read','input','--out','plot.svg']), \
             patch.object(Path,'exists',return_value=False),patch.object(Path,'mkdir'), \
             patch.object(Path,'open') as output,contextlib.redirect_stdout(io.StringIO()), \
             patch.object(plot,'read_batch',return_value=(series(False),planes(96))) as read:
            plot.main()
        read.assert_called_once_with(Path('input').resolve())
        output.assert_called_once_with('x',encoding='utf-8')
        text = output.return_value.__enter__.return_value.write.call_args.args[0]
        self.assertEqual(ET.fromstring(text).attrib['role'],'img')


if __name__ == '__main__':
    unittest.main()
