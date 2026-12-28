"""Small fits without numpy. Points are [[T, value], ...]; relative least squares."""
import math
def solve(A, b):
    n = len(b); M = [r[:] + [y] for r, y in zip(A, b)]
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(M[r][i])); M[i], M[p] = M[p], M[i]
        for r in range(n):
            if r != i:
                f = M[r][i] / M[i][i]; M[r] = [x - f * y for x, y in zip(M[r], M[i])]
    return [M[i][n] / M[i][i] for i in range(n)]
def linear(rows, ys, ws=None):
    ws = ws or [1.0] * len(ys); n = len(rows[0])
    A = [[sum(w * r[i] * r[j] for r, w in zip(rows, ws)) for j in range(n)] for i in range(n)]
    return solve(A, [sum(w * r[i] * y for r, y, w in zip(rows, ys, ws)) for i in range(n)])
def polynomial(pts, deg, T_ref, log=False):
    """a[] for polynomial (or exp_polynomial when log). Use T_ref near the middle of the range."""
    s = 100.0; rows = [[((T - T_ref) / s) ** i for i in range(deg + 1)] for T, _ in pts]
    ys = [math.log(v) if log else v for _, v in pts]; ws = [1.0 if log else 1 / v ** 2 for _, v in pts]
    return [a / s ** i for i, a in enumerate(linear(rows, ys, ws))]
def _scan(f, lo, hi):
    for _ in range(6):
        xs = [lo + (hi - lo) * i / 40 for i in range(41)]; b = min(range(41), key=lambda i: f(xs[i]))
        lo, hi = xs[max(b - 1, 0)], xs[min(b + 1, 40)]
    return (lo + hi) / 2
def vogel(pts):
    """A, B, C of mu = A exp(B/(T-C)); needs 3 or more points."""
    def go(C):
        a, B = linear([[1.0, 1 / (T - C)] for T, _ in pts], [math.log(v) for _, v in pts])
        return a, B, sum((a + B / (T - C) - math.log(v)) ** 2 for T, v in pts)
    Tm = min(T for T, _ in pts); C = _scan(lambda c: go(c)[2], 0.0, Tm - 5); a, B, _ = go(C)
    return {"A": math.exp(a), "B": B, "C": C}
def walther(pts):
    """A, B from [[T_K, nu_cSt], ...]; two points (40 and 100 C) are enough."""
    A, mB = linear([[1.0, math.log10(T)] for T, _ in pts], [math.log10(math.log10(v + 0.7)) for _, v in pts])
    return {"A": A, "B": -mB}
def antoine(pts):
    """A, B, C of 10^(A-B/(T+C)), Pa and K."""
    def go(C):
        A, mB = linear([[1.0, 1 / (T + C)] for T, _ in pts], [math.log10(v) for _, v in pts])
        return A, -mB, sum((A + mB / (T + C) - math.log10(v)) ** 2 for T, v in pts)
    C = _scan(lambda c: go(c)[2], -0.6 * min(T for T, _ in pts), 50.0); A, B, _ = go(C)
    return {"A": A, "B": B, "C": C}
