#!/usr/bin/env python3
"""Verify stride, plane selection, masks, error handling and standalone HTML."""
import base64
import json
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import unittest
import zlib

from test_vtk import ROOT, fixture, TIMES, write_json

TOOL = ROOT/'solver/tools/viewer.py'


class ViewerTests(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory(prefix='solar-view-')
        self.addCleanup(work.cleanup)
        self.run_dir = Path(work.name)/'input'
        self.out = Path(work.name)/'test.html'

    def build(self, shape, mode='lowspeed'):
        axes = fixture(self.run_dir, shape, mode)
        path = self.run_dir/'status.json'
        status = json.loads(path.read_text())
        status.update(name='no </script><script>alert(1)</script>', blocks=1, device='cpu', precision='double')
        write_json(path,status)
        n = shape[0]*shape[1]*shape[2]
        for index in range(len(TIMES)):
            with (self.run_dir/f'fields_{index:06d}.bin').open('r+b') as f:
                f.write(struct.pack(f'<{n}f', *[i/n for i in range(n)]))
        return axes

    def run_cli(self, *args, error=None, count=1):
        cmd = [sys.executable,TOOL,*([self.run_dir]*count),'--out',self.out,*args]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if error:
            self.assertNotEqual(r.returncode,0)
            self.assertNotIn('Traceback',r.stderr)
            self.assertIn(error,r.stderr)
            return
        self.assertEqual(r.returncode,0,r.stderr)
        html = self.out.read_text()
        self.assertNotIn('<script>alert(1)',html)
        self.assertNotIn('__SOLAR_DATA__',html)
        records = json.loads(html.split('<script id="data" type="application/json">',1)[1].split('</script>')[0])
        self.assertEqual(len(records),count)
        return records[0] if count==1 else records

    def test_variants(self):
        self.build([4,1,2])
        self.run_cli('--label','base',count=2,error='one --label per run')
        for bad in ('  ','a\nb','z'*81):
            self.run_cli('--label',bad,error='printable characters')
        tag='</script><script>alert(1)</script>'
        records=self.run_cli('--label',' short ','--label',tag,count=2)
        self.assertEqual([r['label'] for r in records],['short',tag])
        self.assertEqual(records[0]['name'],records[1]['name'])
        self.assertNotIn(str(self.run_dir),self.out.read_text())

    def test_slice(self):
        axes = self.build([4,3,2],'compressible')
        rec = self.run_cli('--stride','3')
        self.assertEqual(rec['x'],axes['x'])
        self.assertEqual(rec['z'],axes['z'])
        self.assertEqual([rec['j'],rec['y']],[1,3])
        self.assertEqual([f['t'] for f in rec['frames']],[0,TIMES[-1]])
        decoded = zlib.decompress(base64.b64decode(rec['frames'][-1]['data'],validate=True))
        src = (self.run_dir/'fields_000002.bin').read_bytes()
        rows = [src[4*(24*d+12*k+4):4*(24*d+12*k+8)] for d in [0,2,3,4,5,6,10,9] for k in range(2)]
        self.assertEqual(decoded,b''.join(rows))
        self.assertEqual(rec['ranges'][6],[1003.25,3016.25])
        self.assertEqual(rec['ranges'][7],[903.25,2916.25])
        self.run_cli(error='choose a new')

    def test_planar(self):
        self.build([4,1,2])
        rec = self.run_cli()
        self.assertNotIn('label',rec)
        self.assertEqual(rec['y'],1)
        self.assertEqual(len(rec['frames']),3)
        self.assertEqual(rec['ranges'][1],[500.25,2513.25])
        self.assertEqual(rec['ranges'][3],[-2213.25,2213.25])
        self.assertEqual(struct.unpack('<8f', zlib.decompress(base64.b64decode(rec['frames'][0]['data']))[-32:]),
                         (1,0,1,1,1,1,1,1))

    def test_rejects_bad_input(self):
        self.build([4,1,2])
        self.run_cli('--stride','0', error='positive stride')
        self.run_cli('--y-index','1',error='outside this run')
        with (self.run_dir/'fields_000002.bin').open('r+b') as f:
            f.write(struct.pack('<f',float('nan')))
        self.run_cli(error='volume fraction')
        (self.run_dir/'fields_000002.bin').write_bytes(b'')
        self.run_cli(error='byte count')
        self.assertFalse(self.out.exists())

    def test_histories(self):
        self.build([4,1,2])
        source=self.run_dir/'history.csv'
        source.write_text('step,time,centroid_z,rise_speed,max_speed\n'
                          '0,0,.25,0,0\n'
                          '1,1.0e-7,.26,.4,.4\n'
                          '2,1.1e-7,.27,1.3,1.5\n'
                          '3,1.2e-7,.27,.1,.1\n'
                          '6,2.5e-6,.32,.2,.25\n'
                          '12,3.625e-5,.39,.3,.4\n')
        rec=self.run_cli('--stride','2')
        self.assertEqual(rec['series'][0]['values'],[.25,.39])
        self.assertEqual(rec['series'][1]['values'],[0,.3])
        self.assertIn([1.1e-7,1.5],rec['series'][2]['samples'])
        self.out.unlink()
        source.write_text(source.read_text().replace('2.5e-6','2.6e-6'))
        self.run_cli(error='history time does not match')

    def test_trajectory(self):
        self.build([4,1,2])
        path=self.run_dir/'status.json'
        status=json.loads(path.read_text())
        status['name']='settling'
        write_json(path,status)
        (self.run_dir/'history.csv').write_text('step,time,centroid_z,rise_speed\n'
            '0,0,.25,0\n6,2.5e-6,.24,-.01\n12,3.625e-5,.21,-.023\n')
        series=self.run_cli()['series']
        self.assertEqual(series[0]['unit'],'mm/s')
        self.assertEqual(series[0]['values'],[0,10,23])
        self.assertAlmostEqual(series[1]['values'][-1],40)


if __name__=='__main__':
    unittest.main()
