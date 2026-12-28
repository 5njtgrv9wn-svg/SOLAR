"""A complete numerical integration can still miss its physical comparison."""
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"tools"))
from run_table import collect


class TestTable(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        folder = self.root/"large_drop"/"gpu"
        folder.mkdir(parents=True)
        self.progress = dict(metal=True,requested=["large_drop"],expected_runs=1,completed_runs=1,
                             failed_runs=0,pressure_misses=0,viscous_misses=0,pressure_refinements=1,
                             studies=dict(large_drop=dict(actual_runs=1,expected_runs=1,returncode=1)),
                             passed=False)
        self.save()
        state = dict(status="complete",mode="lowspeed",device="gpu",precision="single",cells=8,
                     blocks=1,shape=[2,2,2],steps=2,time=.5,frames=2,wall_seconds=.4,alpha_min=0,
                     alpha_max=1,pressure_refinements=1,pressure_misses=0,viscous_misses=0,
                     peak_pressure_residual=.00001,peak_viscous_residual=0,peak_divergence=1.e-6)
        (folder/"status.json").write_text(json.dumps(state))
        (folder/"case.json").write_text("{}")
        self.log = folder/"history.csv"
        self.log.write_text("step,time\n0,0\n2,.5\n")

    def save(self):
        (self.root/"progress.json").write_text(json.dumps(self.progress))

    def test_missed_comparison(self):
        row, = collect([self.root])
        self.assertFalse(row["study_passed"])
        self.assertEqual(row["run"],"gpu")
        self.assertEqual(row["status"],"complete")
        self.assertEqual(row["retries"],"")
        self.assertEqual(len(row["input_sha256"]),64)
        self.progress["passed"] = True
        self.save()
        self.assertRaises(ValueError,collect,[self.root])

    def test_coverage(self):
        self.assertRaises(ValueError,collect,[self.root],True)
        self.assertRaises(ValueError,collect,[self.root]*2)
        self.progress["pressure_refinements"] = 0
        self.save()
        self.assertRaises(ValueError,collect,[self.root])

    def test_history(self):
        for content in ("0,0\n1,.25\n","0,0\n1,.25\n2,.2\n2,.5\n","1,.25\n2,.5\n"):
            self.log.write_text("step,time\n"+content)
            self.assertRaises(ValueError,collect,[self.root])


if __name__ == "__main__":
    unittest.main()
