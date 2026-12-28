"""Analytical and scoring checks for the standing-wave comparison."""
from array import array
import cmath
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
import xml.etree.ElementTree as ET

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"tools"))
import viscous_wave as wave
import viscous_wave_plot as plot
from wave_reference import XI, amplitude, terms


class Wave(unittest.TestCase):
    def test_inviscid_solution(self):
        for ratio in wave.RATIOS:
            for i in range(33):
                tau = i*math.pi/8
                self.assertAlmostEqual(amplitude(tau,ratio,xi=0),math.cos(tau),places=11)
        for args in ((-1,1),(13,10),(1,-1)):
            self.assertRaises(ValueError,amplitude,*args)

    def test_independent_transform(self):
        # Elimination of the two vertical modes on each side gives the
        # fluid impedance Z. This calculation has no quartic-root solve.
        for r in (1,10,.1):
            delta = (r-1)/(r+1)
            for s in (.001,.01,.2,1,10,3-4j,.05+.2j):
                m = cmath.sqrt(1+s/XI)
                Z = XI*(m*(m+1)-delta**2*(m-1)**2/(m+1))
                y = cmath.sqrt(s+XI)
                transformed = sum(w/(y*(y+z)) for w,z in terms(r))
                self.assertLess(abs(transformed-Z/(1+s*Z)),1.e-12)

    def test_reference(self):
        # Independent numerical Laplace inversions at one and two periods.
        for r,initial,final in [(1,.428623798688433,.097365399282849),
                                (10,.490304044643584,.212747277269499)]:
            a = wave.reference(r)
            self.assertEqual(len(a),129)
            for i,value in ((0,1),(64,initial),(128,final)):
                self.assertAlmostEqual(a[i],value,places=12)
            for i in range(0,129,8):
                tau = i*math.pi/32
                self.assertAlmostEqual(a[i],amplitude(tau,r,parts=128),places=11)
                self.assertAlmostEqual(a[i],amplitude(tau,1/r),places=11)

    def test_cosine(self):
        n = 24
        for sign in (-1,0,1):
            h = [1.5+sign*.01*math.cos(2*math.pi*(i+.5)/n) for i in range(n)]
            a = array("d",(max(0,min(1,z*n-k)) for k in range(3*n) for z in h))
            self.assertAlmostEqual(wave.cosine(a,n),sign*.01)
        self.assertAlmostEqual(wave.first_zero([1,-3]),.25/wave.INTERVALS)
        self.assertIsNone(wave.first_zero([1,1]))

    def test_viscosity(self):
        for ratio in wave.RATIOS:
            case,n,limit = wave.specification(ratio,"medium",2)
            self.assertEqual((n,limit),(48,.07))
            a,b = (case["overrides"][f] for f in case["fluids"])
            for key in ("rho","mu"):
                self.assertAlmostEqual(a[key]/b[key],ratio)
            self.assertAlmostEqual(a["mu"]/a["rho"]*wave.K**2/wave.OMEGA,XI)
            self.assertAlmostEqual(case["dt_max"],wave.PERIOD/1920)

    def test_comparison_rules(self):
        table = {tag:dict(rms=error) for tag,error in
                 zip((r[0] for r in wave.plan(True)),(.09,.05,.02,.04,.05,.02))}
        curves = {tag:[1,-1,1] for tag in table}
        self.assertTrue(all(r["passed"] for r in wave.compare(1,table,curves,True)))
        curves["medium_half"] = [1,-.9,1]
        table["fine"]["rms"] = .05
        failed = [r["comparison"] for r in wave.compare(1,table,curves,True) if not r["passed"]]
        self.assertEqual(failed,["rms_fine_below_medium","half_step"])

    def test_step_bound(self):
        for r in wave.RATIOS:
            case,n,_ = wave.specification(r,"coarse",1)
            self.assertLess(wave.step_limit(case,n),case["dt_max"])
            self.assertAlmostEqual(wave.step_limit(case,n),.5/math.sqrt(2*math.pi*24**3))
            for level in ("medium","fine"):
                case,n,_ = wave.specification(r,level,1)
                self.assertEqual(wave.step_limit(case,n),case["dt_max"])

    def test_batch_plan(self):
        for gpu in (True,False):
            with TemporaryDirectory() as folder:
                batch = Path(folder)
                self.assertEqual(gpu,wave.batch_plan(batch,True,gpu))
                protocol = batch/"protocol.json"
                plan = json.loads(protocol.read_text())
                self.assertEqual(len(plan["runs"]),12 if gpu else 8)
                for tag in plan["runs"]:
                    if not tag.endswith("_metal"):
                        (batch/tag).mkdir()
                if gpu:
                    # An interruption before Metal cannot become a successful CPU-only study.
                    self.assertRaises(ValueError,wave.batch_plan,batch,False,False)
                    for tag in plan["runs"]:
                        if tag.endswith("_metal"):
                            (batch/tag).mkdir()
                else:
                    self.assertRaises(ValueError,wave.batch_plan,batch,False,True)
                self.assertEqual(gpu,wave.batch_plan(batch,False,False))
                protocol.write_text("{}")
                self.assertRaises(ValueError,wave.batch_plan,batch,False,False)

    @staticmethod
    def series(metal):
        return [dict(ratio=str(r),frame=str(i),periods=str(i/wave.INTERVALS),
                     time=str(i*wave.PERIOD/wave.INTERVALS),reference=str(a),
                     **{tag:str(a) for tag,*_ in wave.plan(metal)})
                for r in wave.RATIOS for i,a in enumerate(wave.reference(r))]

    def test_figure(self):
        with TemporaryDirectory() as folder:
            for metal in (False,True):
                rows = self.series(metal)
                path = Path(folder)/"test.svg"
                plot.figure(rows).save(path)
                root = ET.parse(path).getroot()
                self.assertEqual(len(root.findall(".//{*}circle")),69)
                text = "".join(root.itertext())
                self.assertIn(("Metal" if metal else "CPU")+" at 96",text)
                self.assertIn("Density ratio 10 to 1",text)

    def test_reject_damaged_series(self):
        rows = self.series(True)
        self.assertRaises(ValueError,plot.parse,rows[:-1])
        for key,value in [("medium","nan"),("fine","inf"),("reference",".12"),
                          ("frame","0"),("time","0"),("periods","1"),("ratio","10")]:
            damaged = list(rows)
            damaged[11] = dict(damaged[11],**{key:value})
            with self.subTest(key=key):
                self.assertRaises(ValueError,plot.parse,damaged)
        rows[57].pop("medium_metal")
        self.assertRaises(ValueError,plot.parse,rows)


if __name__=="__main__":
    unittest.main()
