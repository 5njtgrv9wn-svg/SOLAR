"""Offline acceptance tests separate from consistency between the two readers."""
import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from fluids import api
from fluids.tools import fit, water as iapws


class Records(unittest.TestCase):
    def test_malformed_record(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)/"fluids"/"water.json"
            path.parent.mkdir()
            for field in ('"mu":97.7,"mu":9.77', '"mu":NaN', '"mu":1e500', '"mu":Infinity'):
                path.write_text('{"id":"water","properties":{'+field+'}}')
                with self.assertRaisesRegex(ValueError,"duplicate field|invalid numeric"):
                    api.load("water",data=temp)
            record = api.load("xanthan_0p3").data
            for bounds in ([1,1],[-1,3],[2,1]):
                record["properties"]["viscosity"]["shear_range"] = bounds
                with self.assertRaisesRegex(ValueError,"invalid shear_range"):
                    api.Fluid(record)

    def test_selection(self):
        cli = Path(__file__).resolve().parents[1] / "bin" / "fluid"
        def ids(*args):
            result = subprocess.check_output([cli, *args], text=True)
            return [row.split()[0] for row in result.splitlines()]
        self.assertEqual(ids("--list", "oil"), api.list_fluids("oil"))
        self.assertEqual(ids("--pairs", "water"),
                         sorted("__".join(pair) for pair in api.list_pairs() if "water" in pair))
        for args in (("water","298K"), ("water","air","n/a"), ("water","nan")):
            self.assertNotEqual(subprocess.run([cli, *args], capture_output=True).returncode, 0)

    def test_iapws(self):
        # SR6-08 (2011), Table 8. Table 1 of SR1-86 for saturation.
        f = api.load("water")
        for key, expected, rel in [
                ("viscosity", 889.996774e-6, 1e-8),
                ("thermal_conductivity", 0.606502308, 1e-8),
                ("density", 997.047013, 5e-5),
                ("heat_capacity", 4181.44618, 5e-5),
                ("speed_of_sound", 1496.69922, 5e-5)]:
            self.assertAlmostEqual(f.value(key, 298.15, 1e5) / expected, 1, delta=rel)
        self.assertFalse(f.clamped)
        self.assertGreater(f.latent_heat(300), 2e6)   # J/kg, guard against kJ/kg
        self.assertAlmostEqual(f.p_vap(373.1243)/101325, 1, delta=5e-6)
        for i in range(501):
            t = 273.16 + (375 - 273.16) * i / 500
            for k,v in {**iapws.liquid(t), **iapws.saturation(t)}.items():
                self.assertAlmostEqual(f.value(k,t,1e5)/v, 1, delta=1e-7)

    def test_real_gas_and_liquid_closures(self):
        air = api.load("air")
        self.assertAlmostEqual(air.rho(300, 80000)/air.rho(300, 100000), 0.8)
        self.assertAlmostEqual(air.c(300), air.eos.sound_speed(80000, air.rho(300,80000)))
        helium = api.load("helium")
        self.assertAlmostEqual(helium.mu(300,1e5)/19.912e-6, 1, delta=.005)
        self.assertAlmostEqual(helium.c(300), helium.eos.sound_speed(1e5, helium.rho(300,1e5)))
        # Le Métayer & Saurel Table V, §C. Rounded constants only.
        water = api.load("water").eos
        self.assertAlmostEqual(water.sound_speed(104530, 957.74), 1542, delta=1)
        self.assertGreater(water.rho(104530, 350), 0)
        self.assertLess(water.rho(104530, 350), 1/water.b)

    def test_eos_temperature_range(self):
        # The water EOS has its own range, separate from the liquid property fits.
        water = api.load("water")
        self.assertEqual((water.eos.T_lo, water.eos.T_hi), (300., 500.))
        self.assertGreater(water.rho(298.15), 0)
        self.assertFalse(water.eos.in_range(298.15))
        self.assertGreater(water.p_vap(375), 101325)
        self.assertFalse(water.clamped)
        requests, expected = [], []
        for key, temperatures in (
                ("water", [(298.15, False), (300, True), (350, True), (500, True), (500.01, False)]),
                ("air", [(0, False), (298.15, True)])):
            fluid = api.load(key)
            declared = key == "water"
            self.assertEqual(fluid.eos.has_temperature_range(), declared)
            for T, valid in temperatures:
                self.assertEqual(fluid.eos.in_range(T), valid)
                requests.append(f"eos {key} range {T} 101325 0\n")
                expected.extend([int(declared), int(valid)])
            self.assertFalse(fluid.eos.in_range(math.inf))
            self.assertFalse(fluid.clamped)
        dump = Path(__file__).resolve().parents[1] / "bin" / "dump"
        result = subprocess.check_output([dump], input="".join(requests), text=True)
        self.assertEqual([int(v) for v in result.split()], expected)
        record = api.load("air").data
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp) / "fluids"
            folder.mkdir()
            for bounds in ([0, 500], [500, 300], [300], [300, "500"], [True, 500]):
                record["eos"]["T_range"] = bounds
                with self.assertRaisesRegex(ValueError, "EOS T_range"):
                    api.Eos(record["eos"])
                (folder / "air.json").write_text(json.dumps(record), encoding="utf-8")
                rejected = subprocess.run([dump, tmp], input="eos air range 300 101325 0\n",
                                          capture_output=True, text=True)
                self.assertNotEqual(rejected.returncode, 0)
                self.assertIn("EOS T_range", rejected.stderr)

    def test_real_oils(self):
        for grade, nominal in [(10, .00935), (100, .0965), (1000, .97),
                               (10000, 9.75), (100000, 97.7)]:
            key = "silicone_oil_" + str(grade)
            oil = api.load(key)
            self.assertIn(key, api.list_fluids("oil"))
            self.assertAlmostEqual(oil.mu(298.15)/nominal, 1, delta=.015)
            self.assertGreater(api.pair("air", key).sigma(298.15), 0)
            self.assertFalse(oil.clamped)

    def test_settling_drop(self):
        # Hosokawa et al. (2017), §§3 and 4.2. Both viscosities are dynamic.
        for key, category, rho, mu in [
                ("glycerol_water_535", "liquid", 1132, .00613),
                ("kf96_300", "oil", 967, .299)]:
            self.assertIn(key, api.list_fluids(category))
            fluid = api.load(key)
            self.assertEqual(fluid.rho(298.15), rho)
            self.assertAlmostEqual(fluid.mu(298.15), mu)
            self.assertFalse(fluid.clamped)
            fluid.rho(298.14)
            fluid.mu(298.16)
            self.assertEqual(fluid.clamped, {"density", "viscosity"})
        interface = api.pair("kf96_300", "glycerol_water_535")
        self.assertAlmostEqual(interface.sigma(298.15), .0343)
        self.assertFalse(interface.clamped)
        interface.sigma(298.16)
        self.assertIn("surface_tension", interface.clamped)

    def test_shear_and_flags(self):
        f = api.load("xanthan_0p3")
        self.assertGreater(f.mu(298.15,g=.1), f.mu(298.15,g=100))
        self.assertFalse(f.clamped)
        self.assertAlmostEqual(f.mu(298.15,g=0), 4.5)
        # Eq. 1 evaluated at the characteristic rate, lambda*g = 1.
        self.assertAlmostEqual(f.mu(298.15,g=1/18), .0002 + 4.4998 * 2**(-.32))
        self.assertIn("viscosity",f.clamped)
        self.assertLess(f.mu(298.15,g=1e4), f.mu(298.15,g=1e3))
        with self.assertRaises(ValueError): f.mu(298.15,g=-1)
        with self.assertRaises(ValueError): f.rho(float("nan"))
        with self.assertRaises(KeyError): f.k(298.15)
        water = api.load("water")
        self.assertEqual(water.mu(200), water.mu(273.16))
        self.assertIn("viscosity",water.clamped)
        air = api.load("air")
        self.assertEqual(air.rho(300,2e7), air.rho(300))
        self.assertIn("density", air.clamped)

    def test_interfaces(self):
        surf = api.pair("water","air")
        self.assertAlmostEqual(surf.sigma(293.15), .07274, delta=.00001)
        self.assertAlmostEqual(api.pair("air","silicone_oil_10").sigma(298.15), .0201)
        for grade, sigma in (("roth_m50", .0411), ("roth_m500", .0376)):
            interface = api.pair(grade, "water")
            self.assertAlmostEqual(interface.sigma(293.15), sigma)
            self.assertFalse(interface.clamped)
            interface.sigma(298.15)
            self.assertIn("surface_tension", interface.clamped)
        # A different supplier's grade cannot inherit this measurement.
        with self.assertRaises(KeyError): api.pair("silicone_oil_50", "water")
        self.assertFalse(surf.clamped)
        self.assertEqual(surf.sigma(100), surf.sigma(273.16))
        self.assertIn("surface_tension",surf.clamped)
        for a,b in api.list_pairs():
            self.assertEqual(api.pair(a,b).id,api.pair(b,a).id)
        with self.assertRaises(KeyError): api.pair("air","air")

    def test_refit(self):
        # Repeat each fit solely from its SI points. Detect stale coefficients or units.
        records = [api.load(key).models for key in api.list_fluids()]
        records.extend({"surface_tension":api.pair(a,b).data["surface_tension"]}
                       for a,b in api.list_pairs())
        for props in records:
            for m in props.values():
                if m["provenance"] != "fitted":
                    continue
                kind, pts, q = m["model"],m["fit_points"],m["params"]
                if kind in ("polynomial","exp_polynomial"):
                    coeff = fit.polynomial(pts,len(q["a"])-1,q["T_ref"],kind=="exp_polynomial")
                    got = dict(a=coeff,T_ref=q["T_ref"])
                elif kind == "walther":
                    got = fit.walther([(t,x*1e6) for t,x in m["kinematic_fit_points"]])
                elif kind == "power_law_T":
                    (t0,v0),(t1,v1) = pts
                    got = dict(ref=v0,T0=t0,n=math.log(v1/v0)/math.log(t1/t0))
                elif kind == "vogel" and q["C"] == 0:
                    a,b = fit.linear([[1,1/t] for t,_ in pts],[math.log(x) for _,x in pts])
                    got = dict(A=math.exp(a),B=b,C=0)
                elif kind in ("vogel","antoine"):
                    got = getattr(fit,kind)(pts)
                else:
                    self.fail("no fit recipe for "+kind)
                for t,_ in pts:
                    density=props.get("density")
                    refit=api.evaluate(dict(m,params=got),t,density=density)
                    self.assertAlmostEqual(refit/api.evaluate(m,t,density=density),1,delta=2e-7)


if __name__ == "__main__":
    unittest.main()
