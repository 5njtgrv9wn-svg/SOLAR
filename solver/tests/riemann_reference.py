#!/usr/bin/env python3
"""Independent 1-D Riemann references for the five-equation frozen-alpha model.

All inputs are SI. See docs/research/03-compressible.md for provenance,
derivation, and boundary limitations. No solver modules or time marching.
CSV fields are exact finite-volume averages to roundoff, with u,p recovered
from the averaged state. Use Solution.sample(x, t) for pointwise values.
"""

import argparse
import csv
from dataclasses import asdict, dataclass, replace
import json
from math import expm1, fsum, isclose, isfinite, log, sqrt
import sys


@dataclass(frozen=True)
class EOS:
    gamma: float
    pi: float = 0.0  # pressure offset, Pa

    def __post_init__(self):
        if not (self.gamma > 1 and self.pi >= 0 and isfinite(self.gamma + self.pi)):
            raise ValueError("invalid stiffened-gas constants")


@dataclass(frozen=True)
class State:
    m1: float  # partial densities, kg/m^3
    m2: float
    u: float
    p: float
    alpha: float

    @property
    def rho(self):
        return self.m1 + self.m2

    def scaled(self, ratio, u, p):
        return State(self.m1 * ratio, self.m2 * ratio, u, p, self.alpha)


@dataclass(frozen=True)
class Case:
    eos1: EOS
    eos2: EOS
    left: State
    right: State
    length: float
    x0: float
    time: float
    cells: int

    def coefficients(self, alpha):
        a1 = alpha / (self.eos1.gamma - 1)
        a2 = (1 - alpha) / (self.eos2.gamma - 1)
        return a1 + a2, (a1 + alpha) * self.eos1.pi + (a2 + 1 - alpha) * self.eos2.pi

    def mixture(self, alpha):
        a, b = self.coefficients(alpha)
        return EOS(1 + 1 / a, b / (a + 1))

    def conserved(self, w):
        a, b = self.coefficients(w.alpha)
        mom = w.rho * w.u
        return w.m1, w.m2, mom, a * w.p + b + 0.5 * w.u * mom

    def flux(self, w):
        m1, m2, mom, e = self.conserved(w)
        return m1 * w.u, m2 * w.u, mom * w.u + w.p, (e + w.p) * w.u

    def recover(self, q, alpha):
        a, b = self.coefficients(alpha)
        m1, m2, mom, e = q
        u = mom / (m1 + m2)
        return State(m1, m2, u, (e - b - 0.5 * u * mom) / a, alpha)


AIR = EOS(1.4)
WATER = EOS(6.12, 3.43e8)
CASES = {
    # Wong et al. arXiv:2102.05287, tables 1 and 6. Keep the residual phases.
    "wong": Case(WATER, AIR, State(1000, 1e-8, 0, 1e9, 1 - 1e-8),
                 State(1e-8, 20, 0, 1e5, 1e-8), 1.5, 0.8, 3e-4, 200),
    # Guisset et al., ALE_3D_multimat, section 5.5, pure endpoints.
    "guisset": Case(EOS(4.4, 6e8), AIR, State(1000, 0, 0, 1e9, 1),
                    State(0, 5, 0, 1e5, 0), 1, 0.7, 240e-6, 1000),
    # Manufactured equilibrium test. Its contact cuts a cell at the final time.
    "contact": Case(WATER, AIR, State(1000, 0, 10, 101325, 1),
                    State(0, 1.204, 10, 101325, 0), 1, 0.5, 2.5e-4, 100),
}


class Side:
    """Acoustic wave within a constant-alpha, constant-mass-fraction region."""

    def __init__(self, case, w, sign):
        if not (0 <= w.alpha <= 1 and min(w.m1, w.m2) >= 0 and w.rho > 0
                and all(map(isfinite, (w.rho, w.u, w.p)))):
            raise ValueError("invalid primitive state")
        if (w.alpha == 0) != (w.m1 == 0) or (w.alpha == 1) != (w.m2 == 0):
            raise ValueError("partial density inconsistent with phase volume")
        self.w, self.sign = w, sign
        mix = case.mixture(w.alpha)
        self.g, self.pi = mix.gamma, mix.pi
        self.P = w.p + self.pi
        if self.P <= 0:
            raise ValueError("nonpositive shifted pressure")
        self.c = sqrt(self.g * self.P / w.rho)
        self.beta = (self.g - 1) / (self.g + 1)

    def curve(self, p):
        if p > self.w.p:
            denom = (self.g + 1) * self.w.rho * (p + self.pi + self.beta * self.P)
            return (p - self.w.p) * sqrt(2 / denom)
        ratio = (p + self.pi) / self.P
        z = expm1((self.g - 1) / (2 * self.g) * log(ratio)) if ratio else -1
        return 2 * self.c / (self.g - 1) * z

    def connect(self, p, u):
        r = (p + self.pi) / self.P
        if p > self.w.p:
            factor = (r + self.beta) / (1 + self.beta * r)
            speed = self.c * sqrt(1 + (self.g + 1) * (r - 1) / (2 * self.g))
            self.outer = self.inner = self.w.u + self.sign * speed
            self.kind = "shock"
        else:
            factor = r ** (1 / self.g)
            self.outer = self.w.u + self.sign * self.c
            self.inner = u + self.sign * self.c * sqrt(r / factor)
            self.kind = "fan" if p < self.w.p else "absent"
        self.star = self.w.scaled(factor, u, p)

    def sample(self, xi):
        d = self.sign
        if d * (xi - self.outer) >= 0:
            return self.w
        if d * (xi - self.inner) <= 0:
            return self.star
        u = (2 * (xi - d * self.c) + (self.g - 1) * self.w.u) / (self.g + 1)
        ratio = (d * (xi - u) / self.c) ** (2 / (self.g - 1))
        return self.w.scaled(ratio, u, self.P * ratio ** self.g - self.pi)


class Solution:
    def __init__(self, case):
        self.case = case
        self.left = Side(case, case.left, -1)
        self.right = Side(case, case.right, 1)
        self.p = self._pressure()
        ul = case.left.u - self.left.curve(self.p)
        ur = case.right.u + self.right.curve(self.p)
        if not isclose(ul, ur, rel_tol=2e-12, abs_tol=2e-10):
            raise ArithmeticError("contact velocity mismatch")
        self.u = (ul + ur) / 2
        self.left.connect(self.p, self.u)
        self.right.connect(self.p, self.u)

    def _pressure(self):
        l, r = self.left, self.right
        if l.w.p == r.w.p and l.w.u == r.w.u:
            return l.w.p

        def residual(p):
            return l.curve(p) + r.curve(p) + r.w.u - l.w.u

        lo, hi = -min(l.pi, r.pi), max(l.w.p, r.w.p, 1.0)
        if residual(lo) >= 0:
            raise ValueError("vacuum or loss of hyperbolicity")
        while residual(hi) < 0:
            hi *= 2
            if not isfinite(hi):
                raise ArithmeticError("failed to bracket pressure")
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            value = residual(mid)
            if value == 0 or mid == lo or mid == hi:
                return mid
            if value < 0:
                lo = mid
            else:
                hi = mid
        raise ArithmeticError("pressure bisection did not converge")

    def sample(self, x, t):
        if t == 0:
            return self.case.left if x < self.case.x0 else self.case.right
        if t < 0:
            raise ValueError("negative time")
        xi = (x - self.case.x0) / t
        return (self.left if xi < self.u else self.right).sample(xi)

    def average(self, xlo, xhi, t):
        """Return ((m1,m2,momentum,E), alpha) using d[(x-x0)U-tF]/dx = U."""
        if xlo >= xhi:
            raise ValueError("empty cell")
        case = self.case
        wl, wr = self.sample(xlo, t), self.sample(xhi, t)
        ql, qr = case.conserved(wl), case.conserved(wr)
        if wl == wr:
            return ql, wl.alpha
        width = xhi - xlo
        cut = min(xhi, max(xlo, case.x0 + t * self.u))
        fraction = (cut - xlo) / width
        alpha = fraction * case.left.alpha + (1 - fraction) * case.right.alpha
        if t == 0 or (wl == self.left.star and wr == self.right.star):
            q = tuple(fraction * a + (1 - fraction) * b for a, b in zip(ql, qr))
        else:
            q = tuple(fsum(((xhi - case.x0) * b, -(xlo - case.x0) * a,
                            -t * fb, t * fa)) / width
                      for a, b, fa, fb in zip(ql, qr, case.flux(wl), case.flux(wr)))
        return q, alpha

    def summary(self, t):
        speeds = {"contact": self.u}
        for name, side in (("left", self.left), ("right", self.right)):
            if side.kind == "shock":
                speeds[name + "_shock"] = side.outer
            elif side.kind == "fan":
                speeds[name + "_head"] = side.outer
                speeds[name + "_tail"] = side.inner
        return {"time_s": t, "p_star_Pa": self.p, "u_star_m_s": self.u,
                "left_star": asdict(self.left.star), "right_star": asdict(self.right.star),
                "speed_m_s": speeds,
                "x_m": {k: self.case.x0 + t * s for k, s in speeds.items()}}

    def write_csv(self, stream, cells, t):
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("x", "m1", "m2", "momentum", "energy", "alpha", "rho", "u", "p"))
        for i in range(cells):
            a = self.case.length * i / cells
            b = self.case.length * (i + 1) / cells
            q, alpha = self.average(a, b, t)
            w = self.case.recover(q, alpha)
            writer.writerow(((a + b) / 2, *q, alpha, w.rho, w.u, w.p))


def bubble_incident():
    """Normal shock in air, independently derived from M=1.22 (leftward)."""
    g, mach, rho, p = 1.4, 1.22, 1.204, 101325
    speed = -mach * sqrt(g * p / rho)
    jump = (g + 1) * mach**2 / (2 + (g - 1) * mach**2)
    return {"speed_m_s": speed, "rho_kg_m3": rho * jump, "u_m_s": speed * (1 - 1 / jump),
            "p_Pa": p * (1 + 2 * g / (g + 1) * (mach**2 - 1))}


def check():
    def close(x, y, tol=2e-10):
        if not isclose(x, y, rel_tol=tol, abs_tol=tol):
            raise AssertionError((x, y))

    def jump(case, w0, w1, speed):
        for q0, q1, f0, f1 in zip(case.conserved(w0), case.conserved(w1),
                                  case.flux(w0), case.flux(w1)):
            scale = max(1, abs(f0), abs(f1), abs(speed * q0), abs(speed * q1))
            close(((f1 - f0) - speed * (q1 - q0)) / scale, 0)

    def verify(case):
        sol = Solution(case)
        jump(case, sol.left.star, sol.right.star, sol.u)
        for side in (sol.left, sol.right):
            if side.kind == "shock":
                jump(case, side.w, side.star, side.inner)
            elif side.kind == "fan":
                xi = (side.outer + side.inner) / 2
                w = side.sample(xi)
                close((w.p + side.pi) / side.P, (w.rho / side.w.rho) ** side.g)
                c = sqrt(side.g * (w.p + side.pi) / w.rho)
                close(xi, w.u + side.sign * c)
                close(w.u - side.w.u, side.sign * 2 * (c - side.c) / (side.g - 1))
        # Choose a time before either wave reaches a boundary for this balance.
        t = min(case.time, 0.9 * min(case.x0, case.length - case.x0)
                / max(abs(sol.left.outer), abs(sol.right.outer)))
        cells = 83
        h = case.length / cells
        q = [sol.average(i * h, (i + 1) * h, t)[0] for i in range(cells)]
        initial = sol.average(0, case.length, 0)[0]
        for k, q0 in enumerate(initial):
            delta = t * (case.flux(case.left)[k] - case.flux(case.right)[k])
            close(h * fsum(row[k] for row in q), case.length * q0 + delta)
        return sol

    for case in CASES.values():
        sol = verify(case)
        for i in range(case.cells):
            q, alpha = sol.average(case.length * i / case.cells,
                                   case.length * (i + 1) / case.cells, case.time)
            w = case.recover(q, alpha)
            if min(q[:2]) < 0 or not (0 <= alpha <= 1 and w.p > 0):
                raise AssertionError(w)
            if case == CASES["contact"]:
                close(w.p, case.left.p)
                close(w.u, case.left.u)
    # Both wave directions, shock jumps with nonzero pressure offset and vacuum.
    for u in (100, -100):
        sol = verify(replace(CASES["contact"], left=State(1000, 0, u, 1e5, 1),
                             right=State(1000, 0, -u, 1e5, 1)))
        close(sol.u, 0)
        if (sol.p > 1e5) != (u > 0):
            raise AssertionError(sol.p)
    try:
        Solution(replace(CASES["contact"], left=State(0, 1, -3000, 1e5, 0),
                         right=State(0, 1, 3000, 1e5, 0)))
    except ValueError as exc:
        if "vacuum" not in str(exc):
            raise
    else:
        raise AssertionError("vacuum undetected")
    b = bubble_incident()
    jump(CASES["contact"], State(0, 1.204, 0, 101325, 0),
         State(0, b["rho_kg_m3"], b["u_m_s"], b["p_Pa"], 0), b["speed_m_s"])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--case", choices=tuple(CASES) + ("bubble_incident",), default="wong")
    ap.add_argument("--cells", type=int, help="number of uniform finite volumes")
    ap.add_argument("--time", type=float, help="sample time in seconds")
    ap.add_argument("--csv", metavar="PATH", help="write averages, '-' for stdout")
    ap.add_argument("--check", action="store_true", help="run verification checks and exit")
    args = ap.parse_args()
    if args.check:
        check()
        print("PASS: Riemann jumps, fan invariants, conservation, contact, vacuum and incident shock")
        return
    if args.case == "bubble_incident":
        if args.csv or args.time is not None or args.cells is not None:
            ap.error("bubble_incident reports only the incoming air shock")
        print(json.dumps(bubble_incident(), indent=2))
        return
    case = CASES[args.case]
    sol = Solution(case)
    t = case.time if args.time is None else args.time
    n = case.cells if args.cells is None else args.cells
    if n <= 0 or not (isfinite(t) and t >= 0):
        ap.error("cells must be positive and time finite and nonnegative")
    if args.csv == "-":
        sol.write_csv(sys.stdout, n, t)
    elif args.csv:
        with open(args.csv, "w", newline="") as out:
            sol.write_csv(out, n, t)
    else:
        print(json.dumps(sol.summary(t), indent=2))


if __name__ == "__main__":
    main()
