"""Check the two-state sharp-contact norm separately from the cell-average metric."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"tools"))
from tubes import contact_density_l1, oracle


class SharpContact(unittest.TestCase):
    def setUp(self):
        self.case = oracle.CASES["contact"]
        self.a, self.b = self.case.left.rho, self.case.right.rho

    def test_aligned(self):
        for i in range(5):
            rho = i*[self.a]+(4-i)*[self.b]
            self.assertEqual(contact_density_l1(rho, i*.25, self.case),0)

    def test_exact_means(self):
        # In the second of four cells only a quarter of its length has the left state.
        rho = [self.a,.25*self.a+.75*self.b,self.b,self.b]
        mass = (.3125*self.a+.6875*self.b)
        err = .25*2*.25*.75*(self.a-self.b)
        self.assertAlmostEqual(contact_density_l1(rho,.3125,self.case),err/mass)

    def test_overshoot(self):
        # A value beyond both states has the same error against both reference conventions.
        q = self.a+1
        self.assertAlmostEqual(contact_density_l1([q],.25,self.case),q/(.25*self.a+.75*self.b)-1)
        self.assertRaises(ValueError,contact_density_l1,[],.25,self.case)
        self.assertRaises(ValueError,contact_density_l1,[q],1.25,self.case)


if __name__=="__main__":
    unittest.main()
