#!/usr/bin/env python3
"""Validate the offline selector against the independent record and solver inputs."""
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from fluids import api
from fluids.tools import catalog


class Catalog(unittest.TestCase):
    def test_embedded_inputs(self):
        text=catalog.page()
        payload=json.loads(re.search(r'<script id="library" type="application/json">(.*?)</script>',text,re.S)[1])
        fluids={r['id']:r for r in payload['fluids']}
        self.assertEqual(set(fluids),set(api.list_fluids(data=catalog.DATA)))
        self.assertEqual(len(payload['pairs']),11)
        self.assertIn("default-src 'none'",text)
        self.assertNotRegex(text,r'<script[^>]* src=|<link[^>]* href=|\bfetch\(')
        for pair in payload['pairs']:
            a,b=pair['fluids']
            self.assertEqual(pair['T'],293.15 if 'roth_' in a+b else 298.15)
            self.assertEqual(pair['sigma'],api.pair(a,b,data=catalog.DATA).sigma(pair['T']))
            for inside,outside in ((a,b),(b,a)):
                case=pair['cases'][inside]
                self.assertEqual(case,catalog.drop_case(inside,outside))
                self.assertEqual(case['fluids'],[inside,outside])
                self.assertEqual(case['initial']['background'],outside)
                self.assertEqual(case['initial']['shapes'][0]['fluid'],inside)
                self.assertTrue('overrides' not in case and 'sigma' not in case)
                self.assertEqual(pair['states'][inside],catalog.properties(inside,case['T']))

    def test_invalid_pair(self):
        for pair in [('air','air'),('helium','water'),('xanthan_0p3','air'),('made_up','water')]:
            with self.assertRaisesRegex(ValueError,'surface tension'):
                catalog.drop_case(*pair)

    def test_curve(self):
        for name in api.list_fluids(data=catalog.DATA):
            r=catalog.record(name)
            f=api.load(name,data=catalog.DATA)
            curve=r['curve']
            if not curve:
                self.assertEqual(f.models['viscosity']['model'],'constant')
                continue
            self.assertTrue(all(x[0]<y[0] for x,y in zip(curve,curve[1:])))
            for x,mu in curve:
                t,g=(r['state']['T'],x) if r['shear'] else (x,1.)
                self.assertTrue(math.isfinite(mu) and mu>0)
                self.assertEqual(f.mu(t,catalog.PRESSURE,g),mu)
                if name=='water':
                    self.assertLess(f.p_vap(t),catalog.PRESSURE)
            self.assertFalse(f.clamped)

    def test_template_escaping(self):
        with patch.object(catalog,'payload',return_value={'name':'</script><b> &'}):
            doc=catalog.page()
        self.assertNotIn('</script><b>',doc)
        self.assertIn(r'\u003c/script\u003e',doc)

    def test_cli(self):
        with tempfile.TemporaryDirectory() as folder:
            out=Path(folder)/'case.json'
            command=[sys.executable,catalog.__file__,'--drop','air','water','--out',out]
            subprocess.run(command,check=True,capture_output=True)
            original=out.read_bytes()
            self.assertEqual(json.loads(original),catalog.drop_case('air','water'))
            self.assertNotEqual(subprocess.run(command,capture_output=True).returncode,0)
            self.assertEqual(original,out.read_bytes())


if __name__=='__main__':
    unittest.main()
