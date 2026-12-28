"""Writes made-up fluids that use every formula once, so the C++ and Python readers are compared on all of them."""
import json, os, sys
out = sys.argv[1]
def M(model, params, T=(280.0, 360.0), **more): return dict(model=model, params=params, T_range=list(T), source="s", provenance="published", **more)
lin = M("linear_density", dict(rho0=900.0, T0=300.0, beta=7e-4, p0=1e5, K=1.5e9))
visc = [
    M("sutherland", dict(ref=1.7e-5, T0=273.0, S=111.0)), M("power_law_T", dict(ref=1.7e-5, T0=273.0, n=0.7)), M("constant", dict(value=0.1)),
    M("exp_polynomial", dict(a=[-6.0, -0.02, 1e-4], T_ref=300.0)), M("power_sum", dict(scale=1e-6, T_ref=300.0, a=[280.68, 511.45, 61.131, 0.45903], b=[-1.9, -7.7, -19.6, -40.0])),
    M("polynomial", dict(a=[0.5, -1e-3])), M("vogel", dict(A=1e-4, B=900.0, C=170.0), pressure=dict(model="barus", params=dict(alpha=2e-8, p0=101325.0))),
    M("vogel", dict(A=1e-4, B=900.0, C=170.0), pressure=dict(model="roelands", params=dict(z=0.6, p0=101325.0)), p_range=[1e5, 1e7]),
    M("walther", dict(A=9.418, B=3.6844)),
    M("power_law", dict(K=2.0, n=0.5, mu_min=1e-3, mu_max=50.0)),
    M("carreau_yasuda", dict(mu0=0.056, mu_inf=0.00345, a=2.0, n=0.3568, **{"lambda": 3.313}), shift=dict(type="arrhenius", Ea_over_R=2000.0, T0=310.0)),
    M("cross", dict(mu0=5e3, mu_inf=0.0, m=0.7, **{"lambda": 0.4}), T=(440.0, 500.0), shift=dict(type="wlf", C1=5.0, C2=200.0, T0=463.0), shear_range=[0.1, 100.0]),
    M("cross", dict(mu0=0.2, mu_inf=0.05, m=0.8, **{"lambda": 1e-4}), shift=dict(type="model", T0=313.15, viscosity=dict(model="walther", params=dict(A=9.418, B=3.6844)))),
    M("herschel_bulkley", dict(tau_y=10.0, K=3.0, n=0.4, m=100.0)), M("casson", dict(tau_y=5.0, mu_c=2.0, m=100.0))]
rhos = [M("ideal_gas", dict(R=287.05)), M("tait", dict(rho0=998.0, T0=293.0, beta=3e-4, p0=1e5, B=3e8, C=0.137)), lin, M("polynomial", dict(a=[1000.0, -0.3, -2e-3], T_ref=300.0))]
os.makedirs(out + "/fluids", exist_ok=True); os.makedirs(out + "/pairs", exist_ok=True)
for i, v in enumerate(visc):
    d = dict(id=f"f{i}", name="made up", category="oil", phase="liquid", sources=dict(s=dict(citation="none")),
             properties=dict(density=rhos[i % 4] if i != 8 else lin, viscosity=v, vapor_pressure=M("antoine", dict(A=10.1, B=1700.0, C=-40.0))))
    json.dump(d, open(f"{out}/fluids/f{i}.json", "w"))
json.dump(dict(id="f0__f1", fluids=["f0", "f1"], sources=dict(s={}), surface_tension=M("guggenheim", dict(sigma0=0.2358, Tc=647.096, n=1.256, b=-0.625), T=(273.15, 647.0))), open(out + "/pairs/f0__f1.json", "w"))
