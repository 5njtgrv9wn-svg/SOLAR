"""Offline tests with independently integrated cell averages of spheroids."""
from array import array
from functools import lru_cache
from math import asin, atan2, atanh, cos, fsum, pi, sqrt
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
from bubble_shape import _patch, measure


def quadrature(order):
    """Gauss-Legendre on [0,1], with a cubic map to smooth both endpoints."""
    for j in range(order):
        x = cos(pi*(j+.75)/(order+.5))
        for _ in range(12):
            a,b = 1., x
            for i in range(2,order+1):
                a,b = b, ((2*i-1)*x*b - (i-1)*a)/i
            derivative = order*(a-x*b)/(1-x*x)
            if abs(b/derivative) < 1e-15:
                break
            x -= b/derivative
        t = (x+1)/2
        yield t*t*(3-2*t), 6*t*(1-t)/((1-x*x)*derivative**2)


def averages(n, radii, center=(.5,.5,.5), order=12):
    """Integrate a unit ball over each box after scaling and folding into octants."""
    def intervals(d):
        h = 1/(n*radii[d])
        for i in range(n if d < 2 else 2*n):
            l,r = (i-center[d]*n)*h, (i+1-center[d]*n)*h
            if l >= 1 or r <= -1:
                continue
            if l < 0 < r:
                yield i, (0.,-l)
                yield i, (0.,r)
            else:
                yield i, (l,r) if l>=0 else (-r,-l)

    rule = list(quadrature(order))
    @lru_cache(None)
    def cell(X,Y,Z):
        a,b = X
        c,d = Y
        e,f = Z
        if a*a+c*c+e*e >= 1:
            return 0.
        if b*b+d*d+f*f <= 1:
            return (b-a)*(d-c)*(f-e)

        def section(x):
            # Disk cut by [c,d] × [e,f]. Integrate sqrt(1-x²-y²) in y.
            r2 = 1-x*x
            hi = min(d,sqrt(max(0.,r2-e*e)))
            if hi <= c:
                return 0.
            lo = min(hi,max(c,sqrt(max(0.,r2-f*f))))
            def integral(y):
                z = sqrt(max(0.,r2-y*y))
                return .5*(y*z + r2*atan2(y,z))
            return (lo-c)*(f-e) + integral(hi)-integral(lo)-e*(hi-lo)

        # Partition at each change of disk clipping before quadrature in x.
        knots = {a,b}
        for y in Y:
            for z in Z:
                x = sqrt(max(0.,1-y*y-z*z))
                if a < x < b:
                    knots.add(x)
        knots = sorted(knots)
        return fsum((r-l)*w*section(l+(r-l)*t) for l,r in zip(knots,knots[1:]) for t,w in rule)

    scale = n**3*radii[0]*radii[1]*radii[2]
    values = [0.]*(2*n**3)
    xs,ys,zs = [list(intervals(d)) for d in range(3)]
    for k,z in zs:
        for j,y in ys:
            for i,x in xs:
                values[i+n*(j+n*k)] += scale*cell(x,y,z)
    return array('f',(min(1.,max(0.,v)) for v in values))


def exact(a,c):
    """Volume and surface area with equatorial radius a and polar radius c."""
    if a == c:
        area = 4*pi*a*a
    elif a > c:
        e = sqrt(1-(c/a)**2)
        area = 2*pi*(a*a+c*c*atanh(e)/e)
    else:
        e = sqrt(1-(a/c)**2)
        area = 2*pi*(a*a+a*c*asin(e)/e)
    return 4*pi*a*a*c/3, area


class SurfaceTests(unittest.TestCase):
    def test_planar_cuts(self):
        # The plane intersects the unit cube in a square, a diagonal
        # rectangle, a regular hexagon or a triangle. Several cases cross
        # the exact cube centre and shared edges of the tetrahedra.
        for axes,offset,area in ((1,.5,1.),(2,1.,sqrt(2)),
                                 (3,1.5,3*sqrt(3)/4),(3,.5,sqrt(3)/8)):
            q = [sum((i >> d) & 1 for d in range(axes))-offset for i in range(8)]
            self.assertAlmostEqual(_patch(q,(0,0,0),[1.]*3,[0.]*3),area,places=13)

    def test_spheroids(self):
        # Equal volumes. The oblate spheroid is close to a flattened bubble.
        for a,c in ((.25,.25),(.3125,.16),(.2,.390625)):
            volume,area = exact(a,c)
            phi = (36*pi*volume**2)**(1/3)/area
            for n,err,span in ((32,.017,.022),(48,.006,.008),(64,.002,.008)):
                with self.subTest(a=a,c=c,n=n):
                    alpha = averages(n,(a,a,c))
                    r = measure(alpha,n)
                    self.assertLess(abs(r['volume']/volume-1),1e-8)
                    self.assertLess(abs(r['area']/area-1),err)
                    self.assertLess(abs(r['sphericity']-phi),err)
                    for key,radius in zip(('dx','dy','dz'),(a,a,c)):
                        self.assertLess(abs(r[key]/(2*radius)-1),span)
                    self.assertAlmostEqual(r['dx'],r['dy'],places=13)
                    if a == c:
                        self.assertAlmostEqual(r['dy'],r['dz'],places=13)
                        if n == 32:
                            self.assertGreater(r['sphericity'],1.)  # No clipping.

    def test_translated(self):
        n = 32
        center = (.5+.37/n,.5-.43/n,.5+.19/n)
        for a,c in ((.25,.25),(.3125,.16)):
            alpha = averages(n,(a,a,c),center)
            fine = averages(n,(a,a,c),center,order=24)
            self.assertLess(max(abs(v-w) for v,w in zip(alpha,fine)),1e-7)
            volume,area = exact(a,c)
            r = measure(alpha,n)
            self.assertLess(abs(r['area']/area-1),.017)
            self.assertLess(abs(r['volume']/volume-1),1e-8)

    def test_axis_exchange_and_reflection(self):
        n = 24
        alpha = averages(n,(.31,.23,.19),(.48,.54,.57))
        # (x,y,z) -> (1-z,x,y). Both objects fit in the first cubic metre.
        moved = array('f',[0.])*len(alpha)
        for k in range(n):
            for j in range(n):
                for i in range(n):
                    moved[n-1-k+n*(i+n*j)] = alpha[i+n*(j+n*k)]
        before,after = measure(alpha,n),measure(moved,n)
        for key in ('area','volume','sphericity'):
            self.assertAlmostEqual(before[key],after[key],places=13)
        for a,b in zip(('dx','dy','dz'),('dy','dz','dx')):
            self.assertAlmostEqual(before[a],after[b],places=13)

    def test_components_and_volume(self):
        n = 24
        alpha = averages(n,(.2,.2,.2))
        one = measure(alpha,n)
        both = alpha[:n**3]*2
        r = measure(both,n)
        self.assertAlmostEqual(r['area'],2*one['area'],places=13)
        self.assertAlmostEqual(r['volume'],2*one['volume'],places=13)
        self.assertAlmostEqual(r['dz'],one['dz']+1,places=13)
        # Traces below the threshold contribute to volume, even far from
        # the narrow band used to reconstruct the surface.
        alpha[-1] = .125
        trace = measure(alpha,n)
        self.assertEqual(trace['area'],one['area'])
        self.assertAlmostEqual(trace['volume']-one['volume'],.125/n**3,places=15)

    def test_reject(self):
        n = 16
        alpha = averages(n,(.25,.25,.25))
        for nbad in (0, True, n-1, float(n)):
            with self.assertRaises(ValueError):
                measure(alpha,nbad)
        with self.assertRaises(ValueError):
            measure(alpha[:-1],n)
        empty = array('f',[0.])*len(alpha)
        with self.assertRaisesRegex(ValueError,'no resolved'):
            measure(empty,n)
        empty[n**3//2+n*n//2+n//2] = 1.
        with self.assertRaisesRegex(ValueError,'no resolved'):
            measure(empty,n)
        # Reject a bad value or wall contact even outside the main bubble.
        for v in (-.1,1.001,float('nan'),float('inf')):
            bad = alpha[:]
            bad[-1] = v
            with self.assertRaises(ValueError):
                measure(bad,n)
        for axis,size in enumerate((n,n,2*n)):
            for index in (0,1,size-2,size-1):
                xyz = [n//2,n//2,n//2]
                xyz[axis] = index
                i,j,k = xyz
                bad = alpha[:]
                bad[i+n*(j+n*k)] = .5
                with self.assertRaisesRegex(ValueError,'wall'):
                    measure(bad,n)
        # The raw guard cells are below the threshold but a broad sheet
        # would give a filtered contour too close to the wall.
        bad = alpha[:]
        for k in range(3,6):
            for j in range(3,6):
                p = n*(j+n*k)
                bad[p:p+3] = array('f',[.49,.49,1.])
        with self.assertRaisesRegex(ValueError,'0.5 surface too close'):
            measure(bad,n)


if __name__ == '__main__':
    unittest.main()
