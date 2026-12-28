"""Independent SI targets for verification and regeneration of the water fits.

Equations by the International Association for the Properties of Water and
Steam, SR6-08 (2011) §§2.2 and 7 and SR1-86 (1992) §§2–5.
https://iapws.org/public/documents/fKF3T/LiquidWater.pdf
https://iapws.org/public/documents/6dGkr/Supp-sat.pdf
"""
from math import exp, sqrt


def liquid(T):
    """SR6-08 Eqs. 1–4, Tables 1–3. Values at 0.1 MPa."""
    if not 253.15 <= T <= 383.15:
        raise ValueError("outside IAPWS SR6-08 liquid range")
    R, TR, p = 461.51805, 10., 100000.
    tau, a, b = T/TR, TR/(593-T), TR/(T-232)
    # Each term is (coefficient, exponent) in alpha or beta.
    ga = [(-1.661470539e5, 4), (2.708781640e6, 5), (-1.557191544e8, 7)]
    gb = [(-.8237426256, 2), (1.908956353, 3), (-2.017597384, 4), (.8546361348, 5)]
    va = [(6.74458446e3,4), (-2.22521604e5,5), (1.00231247e8,7),
          (-1.63552118e9,8), (8.32299658e9,9)]
    vb = [(.00578545292,1), (-.0153195665,2), (.0311337859,3),
          (-.0423546241,4), (.0338713507,5), (-.0119946761,6)]
    vpa = [(-7.5245878e-6,1), (-1.3767418e-2,3), (1.0627293e1,5),
           (-2.0457795e2,6), (1.2037414e3,7)]
    vpb = [(-3.1091470e-6,1), (2.8964919e-5,3), (-1.3112763e-4,4),
           (3.0410453e-4,5), (-3.9034594e-4,6), (2.3403117e-4,7), (-4.8510101e-5,9)]

    def pair(left, right, order):
        # Dimensionless derivatives with respect to T/TR.
        return sum(c * (1, sign*n, n*(n+1))[order] * z**(n+order)
                   for series, sign, z in ((left, 1, a), (right, -1, b)) for c, n in series)

    cp = -R * (-8.983025854 + tau * pair(ga, gb, 2))
    v = R*TR/p * (.0193763157 + pair(va, vb, 0))
    vt = R/p * pair(va, vb, 1)
    vp = R*TR/p**2 * pair(vpa, vpb, 0)
    return dict(density=1/v, heat_capacity=cp, speed_of_sound=v/sqrt(-vp-T*vt**2/cp))


def saturation(T):
    """SR1-86 Eqs. 1–3 and the Clapeyron identity, away from the critical point."""
    Tc, pc, rhoc = 647.096, 22.064e6, 322.
    if not 273.16 <= T < Tc:
        raise ValueError("outside liquid-vapor coexistence range")
    z = 1 - T/Tc
    pa = [(-7.85951783,1), (1.84408259,1.5), (-11.7866497,3),
          (22.6807411,3.5), (-15.9618719,4), (1.80122502,7.5)]
    liquid = [(1.99274064,1), (1.09965342,2), (-.510839303,5),
              (-1.75493479,16), (-45.5170352,43), (-6.74694450e5,110)]
    vapor = [(-2.03150240,2), (-2.68302940,4), (-5.38626492,8),
             (-17.2991605,18), (-44.7586581,37), (-63.9201063,71)]
    ln_p = Tc/T * sum(c*z**n for c,n in pa)
    p = pc*exp(ln_p)
    dpdt = -p/T * (ln_p + sum(n*c*z**(n-1) for c,n in pa))
    vl = 1 / (rhoc * (1 + sum(c*z**(n/3) for c,n in liquid)))
    vg = exp(-sum(c*z**(n/6) for c,n in vapor)) / rhoc
    return dict(vapor_pressure=p, latent_heat=T*dpdt*(vg-vl))
