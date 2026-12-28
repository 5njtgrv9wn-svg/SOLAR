"""Check database files: python3 fluids/check.py [files]; all files when none are named."""
import glob, json, math, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from fluids.api import DATA, SHEAR, Eos, evaluate

def check_model(where, m, d, need, err, rep):
    for k in ("model", "params", "T_range", "source", "provenance"):
        if k not in m: err.append(f"{where}: missing {k}"); return
    if m["source"] not in d["sources"]: err.append(f"{where}: source key {m['source']} not in sources")
    lo, hi = m["T_range"]; rho = d.get("properties", {}).get("density")
    if m["model"] == "walther" and rho and not (rho["T_range"][0] <= lo and hi <= rho["T_range"][1]):
        err.append(f"{where}: density range narrower than the viscosity range")
    if not 0 < lo <= hi < math.inf: err.append(f"{where}: bad T_range")
    for key in ("p_range", "shear_range"):
        if m.get(key) is not None:
            x, y = m[key]
            if not 0 <= x <= y < math.inf or (key == "shear_range" and x == y):
                err.append(f"{where}: bad {key}")
    if m.get("pressure") and m["pressure"].get("source") not in d["sources"]:
        err.append(f"{where}: pressure modifier source missing")
    for series in ("a", "b"):
        coeff = m["params"].get(series)
        if isinstance(coeff, list) and not coeff:
            err.append(f"{where}: empty {series} coefficients")
    try:
        for i in range(21):
            T = lo + (hi - lo) * i / 20
            for g in ((1e-3, 1.0, 1e3) if m["model"] in SHEAR else (None,)):
                for p in set(m.get("p_range") or [101325.0]):
                    v = evaluate(m, T, p, g or 0.0, rho)
                    if not (math.isfinite(v) and (v > 0 or (v == 0 and where in ("latent_heat", "surface_tension", "diffusivity")))):
                        err.append(f"{where}: value {v} at T={T}"); return
    except Exception as e: err.append(f"{where}: {type(e).__name__} {e}"); return
    if m["provenance"] == "fitted":
        fp = m.get("fit_points") or []
        if not fp: err.append(f"{where}: fitted without fit_points")
        elif m["model"] not in SHEAR:
            if any(not (lo <= T <= hi and 0 < v < math.inf) for T,v in fp):
                err.append(f"{where}: invalid or out-of-range fit point")
            worst = max(abs(evaluate(m, T, 101325.0, 0.0, rho) / v - 1) for T, v in fp)
            rep.append(f"  {where}: worst fit error {worst:.3%} on {len(fp)} points")
    elif m["provenance"] != "published": err.append(f"{where}: provenance must be published or fitted")
    cs = m.get("checks") or []
    if len(cs) < need: err.append(f"{where}: {len(cs)} checks, need {need}")
    residuals = []
    for c in cs:
        if c.get("source") not in d["sources"]: err.append(f"{where}: check source {c.get('source')} missing")
        if type(c.get("independent")) is not bool: err.append(f"{where}: check must declare independence")
        if not lo <= c["T"] <= hi: err.append(f"{where}: check at T={c['T']} outside range")
        if m.get("p_range") and not m["p_range"][0] <= c.get("p",101325) <= m["p_range"][1]:
            err.append(f"{where}: check pressure outside range")
        if m.get("shear_range") and not m["shear_range"][0] <= c.get("shear_rate",0) <= m["shear_range"][1]:
            err.append(f"{where}: check shear rate outside range")
        if not (0 < c["value"] < math.inf and 0 < c["rtol"] < 1): err.append(f"{where}: invalid check value or tolerance")
        v = evaluate(m, c["T"], c.get("p", 101325.0), c.get("shear_rate") or 0.0, rho); e = v / c["value"] - 1
        residuals.append(abs(e))
        if abs(e) > c.get("rtol", 0.02): err.append(f"{where}: check T={c['T']} gives {v:.5g}, source {c['value']:.5g} ({e:+.2%}, allowed {c.get('rtol', 0.02):.1%})")
    if cs:
        rep.append(f"  {where}: {len(cs)} checks, {sum(c.get('independent') is True for c in cs)} independent, worst {max(residuals):.3%}")

def unique_keys(items):
    result = dict(items)
    if len(items) != len(result): raise ValueError("duplicate JSON key")
    return result

def check_file(path):
    with open(path, encoding="utf-8") as f:
        d = json.load(f, object_pairs_hook=unique_keys)
    err, rep = [], []
    if os.path.basename(path) != d["id"] + ".json": err.append("id and file name differ")
    for key, source in d["sources"].items():
        if not source.get("citation") or not source.get("url","").startswith(("https://","http://")):
            err.append(f"{key}: source lacks citation or URL")
    if "fluids" in d:
        if len(set(d["fluids"])) != 2 or len(d["fluids"]) != 2: err.append("expected two distinct fluids")
        if d["fluids"] != sorted(d["fluids"]) or d["id"] != "__".join(d["fluids"]): err.append("pair id not alphabetical")
        for fluid in d["fluids"]:
            if not os.path.isfile(os.path.join(os.path.dirname(path),"..","fluids",fluid+".json")):
                err.append("unknown pair component " + fluid)
        check_model("surface_tension", d["surface_tension"], d, 1, err, rep)
        if d.get("diffusivity"): check_model("diffusivity", d["diffusivity"], d, 0, err, rep)
    else:
        if not re.fullmatch(r"[a-z][a-z0-9]*(?:_[a-z0-9]+)*", d["id"]): err.append("invalid fluid id")
        if d.get("phase") not in ("liquid","gas"): err.append("missing or invalid phase")
        if d.get("eos"):
            if d["eos"].get("source") not in d["sources"]: err.append("missing EOS source")
            Eos(d["eos"])
        for k in ("density", "viscosity"):
            if k not in d["properties"]: err.append("missing " + k)
        for k, m in d["properties"].items(): check_model(k, m, d, 2 if k in ("density", "viscosity") else 1, err, rep)
        if d.get("speed_of_sound"): check_model("speed_of_sound", d["speed_of_sound"], d, 1, err, rep)
    return err, rep
if __name__ == "__main__":
    bad = 0
    files = sys.argv[1:] or sorted(glob.glob(DATA + "/*/*.json"))
    if not files: sys.exit("No fluid or pair JSON files in " + DATA)
    for f in files:
        try: err, rep = check_file(f)
        except Exception as e: err, rep = [f"{type(e).__name__}: {e}"], []
        bad += bool(err); print(("FAIL " if err else "ok   ") + f)
        for l in rep: print(l)
        for l in err: print("  ERROR " + l)
    print(f"{len(files) - bad} ok, {bad} failed"); sys.exit(bad > 0)
