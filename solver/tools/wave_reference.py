"""Signed small-amplitude response of two deep fluids with equal kinematic viscosity.

Dimensionless time is omega0*t. See docs/research/28-viscous-wave.md.
Equation numbers refer to F. Denner (arXiv:1607.08266).
"""
import cmath
from functools import lru_cache
import math


XI = 0.064720863  # nu*k**2/omega0 in this experiment


@lru_cache(None)
def terms(ratio, xi=XI):
    """Return (weight, root) terms of the initial-value solution, Eqs. 12-13."""
    if not (ratio > 0 and math.isfinite(ratio) and 0 <= xi <= .1):
        raise ValueError("expected positive density ratio and damping parameter in [0,0.1]")
    beta = (ratio/(1+ratio))/(1+ratio)
    b = -4*beta*math.sqrt(xi)
    c = 2*(1-6*beta)*xi
    d = 4*(1-3*beta)*xi**1.5
    h = (1-4*beta)*xi**2

    def poly(z):
        return (((z+b)*z+c)*z+d)*z+1+h

    def derivative(z):
        return ((4*z+3*b)*z+2*c)*z+d

    result = [(4*h/(1+8*h), math.sqrt(xi))]
    # The roots are continuous perturbations of the four roots of z^4+1.
    for j in range(4):
        z = cmath.rect(1., (2*j+1)*math.pi/4)
        for _ in range(30):
            dz = poly(z)/derivative(z)
            z -= dz
            if abs(dz) < 2e-15:
                break
        if abs(poly(z)) > 1e-12 or any(abs(z-r)<1e-8 for _,r in result):
            raise ArithmeticError("quartic root missing or repeated")
        weight = -z/(derivative(z)*(z*z-xi))
        result.append((weight,z))
    if abs(sum(w for w,_ in result)-1)>1e-12:
        raise ArithmeticError("analytical initial amplitude differs from one")
    return tuple(result)


@lru_cache(None)
def _quadrature(parts):
    """Four-point Gauss-Legendre on each subinterval of [0, 1]."""
    rule = []
    for sign in (-1,1):
        x = math.sqrt((3+sign*2*math.sqrt(6/5))/7)
        w = (18-sign*math.sqrt(30))/36
        for i in range(parts):
            for v in (-x,x):
                t = (2*i+1+v)/(2*parts)
                rule.append((w/(2*parts),t*t))
    return tuple(rule)


def _erfc(z, parts):
    # Straight-line integral to a complex argument. Restricted to the first
    # two periods so that this simple quadrature remains well conditioned.
    return 1 - (2*z/math.sqrt(math.pi))*sum(w*cmath.exp(-z*z*t2) for w,t2 in _quadrature(parts))


def amplitude(tau, ratio, xi=XI, parts=64):
    """Amplitude divided by its initial value, including the sign after each zero."""
    if not (0 <= tau <= 4*math.pi+1e-12 and type(parts) is int and parts > 0):
        raise ValueError("expected 0-2 periods and positive quadrature resolution")
    value = sum(w*cmath.exp((z*z-xi)*tau)*_erfc(z*math.sqrt(tau),parts)
                for w,z in terms(ratio,xi))
    if not (abs(value.imag) < 1e-10 and math.isfinite(value.real)):
        raise ArithmeticError("non-real wave response")
    return value.real
