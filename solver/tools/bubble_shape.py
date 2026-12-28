"""Offline 0.5 isosurface of gas volume fraction on a full N × N × 2N tank."""
from math import fsum, isfinite, pi, sqrt


# Vertices 0…7 use binary xyz coordinates. Join each of six face centres
# to its four edges and the cube centre. All 24 tetrahedra have equal volume.
# Adjacent cubes share the same four face triangles, even at a saddle.
_FACES = ((0, 1, 3, 2), (4, 5, 7, 6), (0, 1, 5, 4),
          (2, 3, 7, 6), (0, 2, 6, 4), (1, 3, 7, 5))
_XYZ = [(i & 1, (i >> 1) & 1, i >> 2) for i in range(8)]
_XYZ += [tuple(sum(_XYZ[i][a] for i in f)/4 for a in range(3)) for f in _FACES]
_XYZ.append((.5, .5, .5))


def _cuts(tetra):
    """Ordered edge intersections for each of the 16 sign patterns."""
    cuts = []
    for mask in range(16):
        a = [v for j,v in enumerate(tetra) if mask & (1 << j)]
        b = [v for v in tetra if v not in a]
        if len(a) > len(b):
            a, b = b, a
        # One vertex on one side gives a triangle. With two on each side
        # walk the quadrilateral by alternating changes of the endpoints.
        edges = [(v,w) for v in a for w in b]
        if len(edges) == 4:
            edges[2], edges[3] = edges[3], edges[2]
        cuts.append(tuple((min(v,w), max(v,w)) for v,w in edges))
    return cuts


_TETS = [(a,b,f,_cuts((a,b,f,14))) for f,face in enumerate(_FACES,8)
         for a,b in zip(face,face[1:]+face[:1])]


def _patch(values, origin, lo, hi):
    """Area in grid units of one cut cube. Update extrema of all intersections."""
    values.extend(fsum(values[v] for v in face)*.25 for face in _FACES)
    values.append(fsum(values[:8])*.125)
    signs = [v > 0 for v in values]
    points = {}
    area = 0.
    for a,b,c,cuts in _TETS:
        mask = signs[a] + 2*signs[b] + 4*signs[c] + 8*signs[14]
        if mask == 0 or mask == 15:
            continue
        polygon = []
        for edge in cuts[mask]:
            point = points.get(edge)
            if point is None:
                i,j = edge
                u = values[i]/(values[i]-values[j])
                x,y,z = _XYZ[i]
                r,s,t = _XYZ[j]
                point = (x+u*(r-x), y+u*(s-y), z+u*(t-z))
                points[edge] = point
            polygon.append(point)
        # Half the cross product of the diagonals of a planar quadrilateral.
        # For a triangle, use its third vertex twice.
        p,q,r = polygon[:3]
        s = polygon[-1]
        x,y,z = r[0]-p[0], r[1]-p[1], r[2]-p[2]
        u,v,w = s[0]-q[0], s[1]-q[1], s[2]-q[2]
        area += .5*sqrt((y*w-z*v)**2 + (z*u-x*w)**2 + (x*v-y*u)**2)
    for point in points.values():
        for axis in range(3):
            x = origin[axis] + point[axis]
            if x < lo[axis]:
                lo[axis] = x
            if x > hi[axis]:
                hi[axis] = x
    return area


def _bounds(alpha, n):
    """Tight box of possibly interior centres. Positive filter weights limit its growth."""
    low, high = [n,n,2*n], [-1,-1,-1]
    for offset in range(0,len(alpha),n):
        row = alpha[offset:offset+n]
        top = max(row)
        if top > 1 or min(row) < 0:
            raise ValueError('bubble fraction outside [0,1]')
        if top < .5:
            continue
        k,j = divmod(offset//n,n)
        left = next(i for i,v in enumerate(row) if v >= .5)
        right = n-1-next(i for i,v in enumerate(reversed(row)) if v >= .5)
        low = [min(low[0],left), min(low[1],j), min(low[2],k)]
        high = [max(high[0],right), max(high[1],j), max(high[2],k)]
    if high[0] < 0:
        raise ValueError('no resolved 0.5 surface')
    bounds = []
    for a,b,size in zip(low,high,(n,n,2*n)):
        if a < 2 or b >= size-2:
            raise ValueError('bubble too close to a wall')
        # Include a one-cell filter halo plus an exterior layer. All filter
        # stencils stay inside the tank, with no assumed wall extension.
        bounds.append((max(1,a-2),min(size-2,b+2)))
    return bounds


def _smooth(a,b,c):
    # Cubic B-spline weights sampled at integer offsets. The variance
    # per axis is 1/3 cell² and the fourth moment is 3 times its square.
    # Divide just once at the end to preserve exact ties in binary masks.
    return [(x+z)+4*y for x,y,z in zip(a,b,c)]


def _planes(alpha,n,bounds):
    """Stream a centred separable [1,4,1]/6 filter through the cropped box."""
    (x0,x1),(y0,y1),(z0,z1) = bounds
    prev = []
    for k in range(z0-1,z1+2):
        rows = []
        for j in range(y0-1,y1+2):
            offset = n*(j+n*k)
            r = alpha[offset+x0-1:offset+x1+2]
            rows.append(_smooth(r,r[1:],r[2:]))
        prev.append([_smooth(a,b,c) for a,b,c in zip(rows,rows[1:],rows[2:])])
        if len(prev) == 3:
            plane = [[v/216 for v in _smooth(a,b,c)] for a,b,c in zip(*prev)]
            prev.pop(0)
            # A strict exterior on all six sides and matching tetrahedral
            # faces imply a closed surface, including disconnected bubbles.
            if (max(plane[0]) >= .5 or max(plane[-1]) >= .5
                    or any(r[0] >= .5 or r[-1] >= .5 for r in plane)
                    or (k-1 in (z0,z1) and any(max(r) >= .5 for r in plane))):
                raise ValueError('0.5 surface too close to a wall')
            yield plane


def measure(alpha, n):
    """Measure bubble fraction alpha[i + n*(j + n*k)] in a 1 × 1 × 2 m box.

    Supply the full Float32 field with bubble = 1 and liquid = 0. The two
    outermost layers at each wall must stay below 0.5. Sum the original
    volume fractions, then measure all closed components of the filtered
    piecewise linear 0.5 surface. Exact ties count as exterior. Spans are
    axis-aligned extents in metres. Sphericity uses the original volume
    and is deliberately unclipped to expose finite-grid bias.
    """
    if type(n) is not int or n < 5 or len(alpha) != 2*n**3:
        raise ValueError('expected a full n × n × 2n bubble field')
    volume = fsum(alpha)/n**3
    if not isfinite(volume):
        raise ValueError('nonfinite bubble fraction')
    bounds = _bounds(alpha,n)
    lo, hi = [2*n]*3, [0]*3
    layers = _planes(alpha,n,bounds)
    prev = next(layers)
    areas = []
    for k,layer in enumerate(layers):
        for j,(a,b,c,d) in enumerate(zip(prev,prev[1:],layer,layer[1:])):
            if max(max(a),max(b),max(c),max(d)) <= .5:
                continue
            for i in range(len(a)-1):
                r = i+1
                q = [a[i],a[r],b[i],b[r],c[i],c[r],d[i],d[r]]
                if min(q) <= .5 < max(q):
                    areas.append(_patch([v-.5 for v in q],(i,j,k),lo,hi))
        prev = layer
    area = fsum(areas)/n**2
    if not area > 0:
        raise ValueError('no resolved 0.5 surface')
    dx,dy,dz = [(b-a)/n for a,b in zip(lo,hi)]
    return dict(area=area, volume=volume, sphericity=(36*pi*volume**2)**(1/3)/area,
                dx=dx, dy=dy, dz=dz)
