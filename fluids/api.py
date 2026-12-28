"""Solar fluids database in Python (standard library only). Format: FORMAT.md.

    from fluids.api import load, pair, list_fluids
    water = load("water"); water.mu(293.15); water.rho(293.15, 1e5)
    pair("air", "water").sigma(293.15)

SI units. Fluid and pair properties use the edge value outside their temperature or
pressure range and add the property's name to .clamped. Direct shear formulas extend
past the measured interval with a flag. Check eos.in_range(T) separately before using
EOS formulas, which leave the supplied state unchanged.
"""
import json, math, os

DATA = os.environ.get("SOLAR_FLUIDS") or os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
SHEAR = ("power_law", "carreau_yasuda", "cross", "herschel_bulkley", "casson")


def _scalar(m, T, p, density):
    n, q = m["model"], m["params"]
    if n == "constant": return q["value"]
    if n in ("polynomial", "exp_polynomial"):
        x = T - (q.get("T_ref") or 0.0); v = 0.0
        for a in reversed(q["a"]): v = v * x + a
        return v if n == "polynomial" else math.exp(v)
    if n == "power_sum":
        if len(q["a"]) != len(q["b"]): raise ValueError("power_sum: a and b differ in length")
        return q["scale"] * sum(a * (T / q["T_ref"]) ** b for a, b in zip(q["a"], q["b"]))
    if n == "sutherland": return q["ref"] * (T / q["T0"]) ** 1.5 * (q["T0"] + q["S"]) / (T + q["S"])
    if n == "power_law_T": return q["ref"] * (T / q["T0"]) ** q["n"]
    if n == "vogel": return q["A"] * math.exp(q["B"] / (T - q["C"]))
    if n == "walther":
        nu = 10 ** (10 ** (q["A"] - q["B"] * math.log10(T))) - 0.7
        return nu * 1e-6 * evaluate(density, T, p)
    if n == "ideal_gas": return p / (q["R"] * T)
    if n == "linear_density":
        v = q["rho0"] * (1 - q["beta"] * (T - q["T0"]))
        return v * (1 + (p - q["p0"]) / q["K"]) if q.get("K") else v
    if n == "tait":
        return q["rho0"] * (1 - q["beta"] * (T - q["T0"])) / (1 - q["C"] * math.log((q["B"] + p) / (q["B"] + q["p0"])))
    if n == "antoine": return 10 ** (q["A"] - q["B"] / (T + q["C"]))
    if n == "guggenheim":
        t = max(0.0, 1 - T / q["Tc"]); return q["sigma0"] * t ** q["n"] * (1 + (q.get("b") or 0.0) * t)
    raise ValueError("unknown model " + n)


def _shear(m, T, g, density):
    n, q, s, aT = m["model"], m["params"], m.get("shift"), 1.0
    if s:
        if s["type"] == "arrhenius": aT = math.exp(s["Ea_over_R"] * (1 / T - 1 / s["T0"]))
        elif s["type"] == "wlf": aT = 10 ** (-s["C1"] * (T - s["T0"]) / (s["C2"] + T - s["T0"]))
        elif s["type"] == "model":
            def reference(temp):
                return evaluate(s["viscosity"], temp, density=density)
            aT = reference(T) / reference(s["T0"])
        else: raise ValueError("unknown shift " + s["type"])
    g = max(g * aT, 1e-12)
    if n == "power_law": v = min(max(q["K"] * g ** (q["n"] - 1), q["mu_min"]), q["mu_max"])
    elif n == "carreau_yasuda": v = q["mu_inf"] + (q["mu0"] - q["mu_inf"]) * (1 + (q["lambda"] * g) ** q["a"]) ** ((q["n"] - 1) / q["a"])
    elif n == "cross": v = q["mu_inf"] + (q["mu0"] - q["mu_inf"]) / (1 + (q["lambda"] * g) ** q["m"])
    elif n == "herschel_bulkley": v = q["K"] * g ** (q["n"] - 1) - q["tau_y"] * math.expm1(-q["m"] * g) / g
    elif n == "casson": v = (math.sqrt(q["mu_c"]) - math.sqrt(q["tau_y"] / g) * math.expm1(-math.sqrt(q["m"] * g))) ** 2
    return v * aT


def clamp(m, T, p):
    if not math.isfinite(T) or not math.isfinite(p): raise ValueError("nonfinite temperature or pressure")
    # A nested shift formula can inherit its parent model's operating window.
    lo, hi = m.get("T_range", (0, math.inf)); T2 = min(max(T, lo), hi)
    if m.get("p_range"): p2 = min(max(p, m["p_range"][0]), m["p_range"][1])
    else: p2 = p
    return T2, p2


def evaluate(m, T, p=101325.0, g=0.0, density=None):
    """Value of one MODEL (a dict from the file), clamped to its range."""
    if not math.isfinite(g) or g < 0: raise ValueError("expected finite nonnegative shear rate")
    T, p = clamp(m, T, p)
    v = _shear(m, T, g, density) if m["model"] in SHEAR else _scalar(m, T, p, density)
    P = m.get("pressure")
    if P:
        q = P["params"]; dp = p - q["p0"]
        if P["model"] == "barus": v *= math.exp(q["alpha"] * dp)
        elif P["model"] == "roelands": v *= math.exp((math.log(v) + 9.67) * ((1 + 5.1e-9 * dp) ** q["z"] - 1))
        else: raise ValueError("unknown pressure model " + P["model"])
    if not math.isfinite(v): raise ValueError("nonfinite property")
    return v


class Eos:
    """ideal_gas, stiffened_gas or noble_abel_stiffened_gas:
    p = (gamma-1) rho (e-q) / (1-b rho) - gamma p_inf, with p_inf = q = b = 0 when absent.
    Check in_range(T) separately. EOS formulas use the supplied state unchanged."""
    def __init__(self, e):
        self.type, self.gamma = e["type"], e["gamma"]
        if self.type not in ("ideal_gas", "stiffened_gas", "noble_abel_stiffened_gas"):
            raise ValueError("unknown eos " + self.type)
        if self.gamma <= 1: raise ValueError("expected gamma > 1")
        self.p_inf, self.q, self.b = (e.get(k) or 0.0 for k in ("p_inf", "q", "b"))
        self.cv = e["R"] / (self.gamma - 1) if self.type == "ideal_gas" else (e.get("cv") or 0.0)
        if self.cv <= 0 or self.b < 0: raise ValueError("invalid EOS heat capacity or co-volume")
        self.T_lo, self.T_hi = 0.0, math.inf
        bounds = e.get("T_range")
        if bounds is not None:
            if (not isinstance(bounds, list) or len(bounds) != 2 or
                    any(type(t) not in (int, float) for t in bounds) or
                    not 0 < bounds[0] <= bounds[1] < math.inf):
                raise ValueError("invalid EOS T_range")
            self.T_lo, self.T_hi = bounds
    def has_temperature_range(self): return math.isfinite(self.T_hi)
    def in_range(self, T):
        """Positive finite temperature within any declared EOS limits, in kelvin."""
        return math.isfinite(T) and T > 0 and self.T_lo <= T <= self.T_hi
    def rho(self, p, T): return 1 / (self.b + (self.gamma - 1) * self.cv * T / (p + self.p_inf))
    def sound_speed(self, p, rho): return math.sqrt(self.gamma * (p + self.p_inf) / (rho * (1 - self.b * rho)))


class Fluid:
    def __init__(self, d):
        self.data, self.id, self.name = d, d["id"], d["name"]
        self.models = dict(d["properties"])
        if d.get("speed_of_sound"): self.models["speed_of_sound"] = d["speed_of_sound"]
        for model in self.models.values():
            r = model.get("shear_range")
            if r is not None and (not isinstance(r, list) or len(r) != 2 or
                                  any(type(x) not in (int, float) for x in r) or
                                  not 0 <= r[0] < r[1] < math.inf):
                raise ValueError("invalid shear_range")
        self.eos = Eos(d["eos"]) if d.get("eos") else None
        self.clamped = set()
    def has(self, prop): return prop in self.models
    def value(self, prop, T, p=101325.0, g=0.0):
        if prop not in self.models: raise KeyError(f"{self.id} has no {prop} in the database")
        m = self.models[prop]; r = m.get("shear_range")
        if clamp(m, T, p) != (T, p) or (r and not r[0] <= g <= r[1]): self.clamped.add(prop)
        return evaluate(m, T, p, g, self.models["density"])
    def rho(self, T, p=101325.0): return self.value("density", T, p)
    def mu(self, T, p=101325.0, g=0.0): return self.value("viscosity", T, p, g)
    def k(self, T): return self.value("thermal_conductivity", T)
    def cp(self, T): return self.value("heat_capacity", T)
    def c(self, T): return self.value("speed_of_sound", T)
    def p_vap(self, T): return self.value("vapor_pressure", T)
    def latent_heat(self, T): return self.value("latent_heat", T)


class Pair:
    def __init__(self, d): self.data, self.id, self.clamped = d, d["id"], set()
    def sigma(self, T):
        m = self.data["surface_tension"]
        if clamp(m, T, 0.0)[0] != T: self.clamped.add("surface_tension")
        return evaluate(m, T)


def _unique(pairs):
    record = {}
    for key, value in pairs:
        if key in record:
            raise ValueError(f"duplicate field {key!r} in fluid database")
        record[key] = value
    return record


def _finite(text):
    value = float(text)
    if not math.isfinite(value):
        raise ValueError(f"invalid numeric value {text} in fluid database")
    return value


def _read(kind, name, data):
    path = os.path.join(data, kind, name + ".json")
    if not os.path.exists(path): raise KeyError(f"no file {path}; see list_fluids()")
    with open(path, encoding="utf-8") as f:
        d = json.load(f, object_pairs_hook=_unique, parse_float=_finite, parse_constant=_finite)
    if d.get("id") != name: raise ValueError(f"{path}: id and file name differ")
    return d
def load(id, data=DATA): return Fluid(_read("fluids", id, data))
def pair(a, b, data=DATA): return Pair(_read("pairs", "__".join(sorted((a, b))), data))
def list_fluids(category=None, data=DATA):
    ids = sorted(f[:-5] for f in os.listdir(os.path.join(data, "fluids")) if f.endswith(".json"))
    return [i for i in ids if category is None or _read("fluids", i, data)["category"] == category]
def list_pairs(data=DATA): return sorted(tuple(f[:-5].split("__")) for f in os.listdir(os.path.join(data, "pairs")) if f.endswith(".json"))
