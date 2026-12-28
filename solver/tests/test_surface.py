#!/usr/bin/env python3
"""Decode the offline volume transfer and exercise unsupported inputs."""
import base64
import json
import math
import struct
import subprocess
import sys
import tempfile
import unittest
import zlib
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'solver/tools'))
import surface
from snapshots import FIELDS


class Surface(unittest.TestCase):
    def setUp(self):
        folder=tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.work=Path(folder.name)
        self.run=self.work/'run'
        self.run.mkdir()
        self.write('status.json',dict(status='complete',name='jet',mode='lowspeed',device='cpu',precision='double',
                                     blocks=2,shape=[3,4,5],frames=3,cells=60,steps=10,time=1,
                                     fluids=[dict(id='water'),dict(id='air')]))
        self.write('axes.json',dict(x=[0,.1,.2,.3],y=list(range(5)),z=list(range(-5,1))))
        for f in range(3):
            data=f'fields_{f:06d}.bin'
            names=FIELDS['lowspeed']
            self.write(f'fields_{f:06d}.json',dict(time=f/2,step=5*f,file=data,axes='axes.json',dtype='<f4',
                       layout='variable,k,j,i',shape=[7,5,4,3],variables=list(names),units=list(names.values()),
                       fluids=['water','air']))
            a=[i/59 for i in range(60)]
            fields=[a,[1-v for v in a],[3*f]*60,[4*f]*60,[0]*60,[i-15 for i in range(60)],[1]*60]
            with (self.run/data).open('wb') as file:
                for values in fields:
                    file.write(struct.pack('<60f',*values))

    def write(self,name,data):
        (self.run/name).write_text(json.dumps(data))

    def change(self,path,**overrides):
        self.write(path,dict(surface.read_json(self.run/path),**overrides))

    def test_channels(self):
        r=surface.pack(self.run,2)
        self.assertEqual(r['span'],[.3,4,5])
        self.assertEqual(r['speed'],10.)
        self.assertEqual(r['pressure'],[-15,44])
        self.assertFalse(r['mirror'])
        self.assertEqual([f['index'] for f in r['frames']],[0,2])
        for f in r['frames']:
            rgb=zlib.decompress(base64.b64decode(f['data']))
            self.assertEqual(len(rgb),180)
            for i in range(60):
                a,v,p=rgb[3*i:3*i+3]
                self.assertLess(abs(a/255-i/59),.5/255+1e-7)
                self.assertLess(abs(p/255-i/59),.5/255+1e-7)
                self.assertEqual(v,255 if f['index'] else 0)

    def test_crop(self):
        a=[0.]*1000
        self.assertEqual(surface.bounds(a,(10,10,10)),[[0]*3,[1]*3])
        a[673]=.5
        self.assertEqual(surface.bounds(a,(10,10,10)),[[.1,.5,.4],[.6,1.,.9]])
        self.assertEqual(surface.channel([.4]*6,.4,.4),bytes(6))

    def test_unsupported_grids(self):
        self.change('status.json',cells=59)
        with self.assertRaisesRegex(ValueError,'masked'):
            surface.pack(self.run)
        self.change('status.json',cells=60)
        self.change('axes.json',x=[0,.08,.2,.3])
        with self.assertRaisesRegex(ValueError,'stretched'):
            surface.pack(self.run)

    def test_invalid_samples(self):
        with (self.run/'fields_000000.bin').open('r+b') as file:
            file.write(struct.pack('<f',math.nan))
        with self.assertRaisesRegex(ValueError,'nonfinite'):
            surface.pack(self.run)
        with (self.run/'fields_000000.bin').open('r+b') as file:
            file.write(struct.pack('<f',.7))
        with self.assertRaisesRegex(ValueError,'inconsistent'):
            surface.pack(self.run)

    def test_archive(self):
        target=self.work/'3D output.html'
        self.change('status.json',name='</script><script>notCode()</script>')
        args=[sys.executable,surface.__file__,self.run,self.run,'--stride','3','--out',target]
        subprocess.run(args,check=True,capture_output=True)
        body=target.read_text()
        self.assertNotIn('</script><script>notCode',body)
        self.assertNotIn('__SOLAR_VOLUMES__',body)
        self.assertIn("connect-src 'none'",body)
        runs=json.loads(body.split('const runs=',1)[1].split(';\n',1)[0])
        self.assertEqual(len(runs),2)
        self.assertEqual([f['index'] for f in runs[0]['frames']],[0,2])
        self.assertNotEqual(subprocess.run(args,capture_output=True).returncode,0)
        self.assertEqual(target.read_text(),body)


if __name__=='__main__':
    unittest.main()
