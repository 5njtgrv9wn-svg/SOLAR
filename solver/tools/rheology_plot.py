#!/usr/bin/env python3
"""Plot the two pipe problems from their scored profiles, using only the standard library."""
import argparse
import csv
import math
from pathlib import Path
if __package__:
    from . import rheology as model
    from .interfaces import COARSE, EDGE, FINE, GRID, INK, LIGHT, NOTE, Figure
    from .snapshots import check
else:
    import rheology as model
    from interfaces import COARSE, EDGE, FINE, GRID, INK, LIGHT, NOTE, Figure
    from snapshots import check


def series(folder):
    with (folder/'rheology.csv').open() as f:
        runs = list(csv.DictReader(f))
    with (folder/'rheology_profiles.csv').open() as f:
        data = list(csv.DictReader(f))
    grid = {}
    for run in runs:
        if run['study'] != 'grid' or run['device'] != 'cpu':
            continue
        kind, n = run['case'], int(run['nr'])
        check(kind in ('core','oil') and (kind,n) not in grid, 'unexpected or duplicate grid')
        check(run['passed'] == 'True' and run['precision'] == 'double', 'need passing CPU double pipe runs')
        tag = f"{kind}_grid_{n}_{run['steps']}_cpu"
        samples = [(float(r['radius_m']),float(r['computed_m_s']),float(r['reference_m_s']))
                   for r in data if r['run'] == tag]
        check(len(samples)==n, f'{tag}: wrong sample count')
        values = []
        for j,(radius,u,exact) in enumerate(samples):
            expected = (j+.5)*model.R/n
            ref = model.core_velocity if kind=='core' else model.oil_velocity
            check(math.isclose(radius,expected,abs_tol=1e-12) and math.isclose(ref(radius),exact,abs_tol=1e-12)
                  and math.isfinite(u) and u>=0, f'{tag}: invalid profile')
            values.append(u)
        if kind=='core':
            edge = model.edge_shear(values,n)
            check(all(math.isclose(float(run[k]),v,abs_tol=2e-7) for k,v in edge.items()),'inconsistent shear check')
        grid[kind,n]=run,samples
    check(set(grid)=={(k,n) for k in ('oil','core') for n in (16,32,64)},'need both pipe grid studies')
    return grid


def plot(folder, out):
    check(not out.exists(), f'{out} exists')
    grid = series(folder)
    fig = Figure('Viscous flow in a pipe',
                 'Computed and analytical velocity profiles, shear-dependent viscosity and numerical errors.',905)
    fig.text(42,87,'Axisymmetric flow   /   10 mm radius   /   0.2 m s⁻² axial acceleration   /   CPU double',17)
    fig.key(769,53,'Reference',INK)
    for x,n,c in ((947,16,COARSE),(1067,64,FINE)):
        fig.dot(x,48,5,c)
        fig.text(x+13,53,f'{n} cells',17,INK)
    fig.text(1178,87,'Cell centres along the radius',16,NOTE,400,'end')
    for kind,left,title,caption,fac,upper,ticks,ref in (
            ('oil',42,'A   Silicone oil at startup','97.7 Pa s  /  0.2 ms after release',
             1e6,35,range(0,36,5),model.oil_velocity),
            ('core',632,'B   Xanthan core inside an oil annulus','0.3 wt% solution  /  9.75 Pa s oil  /  0.1 s',
             1e3,1,[0,.2,.4,.6,.8,1],model.core_velocity)):
        fig.text(left,150,title,22,INK,700)
        fig.text(left,178,caption,17)
        label = 'Speed (μm/s)' if kind=='oil' else 'Speed (mm/s)'
        pos = fig.axes(left+71,207,470,211,(0,10),(0,upper),range(0,11,2),ticks,'Radius (mm)',label)
        if kind=='core':
            fig.path([pos(5,0),pos(5,1)],NOTE,1.5,'4 5')
            fig.text(*pos(4.74,.90),'Core',15,FINE,700,'end')
            fig.text(*pos(5.26,.90),'Oil',15,NOTE,700)
        fig.path([pos(i/20,ref(i/20000)*fac) for i in range(201)],INK,2.5)
        for n,color,r in ((16,COARSE,4.2),(64,FINE,2.7)):
            for x,y,_ in grid[kind,n][1]:
                check(y*fac<=upper,'profile out of plot bounds')
                fig.dot(*pos(1000*x,y*fac),r,color)
    fig.path([(42,496),(1178,496)],EDGE,1)
    fig.text(42,534,'C   Apparent viscosity in the core',22,INK,700)
    fig.text(42,562,'From the final velocity gradient and the measured shear law',16)
    pos=fig.axes(113,589,470,196,(0,5),(1,5),range(6),range(1,6),'Radius (mm)','Viscosity (Pa s)')
    def exact_mu(r):
        tau=.5*model.G*1000*r
        return model.viscosity(model.bisect(lambda g:g*model.viscosity(g)-tau,0.,model.GMAX))
    fig.path([pos(i/40,exact_mu(i/40000)) for i in range(201)],INK,2.5)
    for n,color,r in ((16,COARSE,4.2),(64,FINE,3.1)):
        row,profile=grid['core',n]
        u=[v for _,v,_ in profile]
        for j in range(n//2):
            if j==n//2-1:
                rate=float(row['edge_rate_s_inv'])
            else:
                rate=abs(u[j+1]-u[max(j-1,0)])/(2*model.R/n)
            fig.dot(*pos(1000*profile[j][0],model.viscosity(rate)),r,color)
    fig.text(632,534,'D   Error with grid refinement',22,INK,700)
    fig.text(632,562,'The last column checks one cell on the core side of the interface.',16)
    for x,top,bottom in ((639,'Radial','cells'),(858,'Oil speed','L² error'),(1005,'Core case','L² error'),
                         (1166,'Edge μ','error')):
        for y,label in ((608,top),(629,bottom)):
            fig.text(x,y,label,16,NOTE,600,'start' if x==639 else 'end')
    for i,n in enumerate((16,32,64)):
        y=673+i*48
        if n==64:
            fig.path([(631,y-30),(1178,y-30),(1178,y+14),(631,y+14)],LIGHT,0,fill=LIGHT)
        fig.path([(631,y-32),(1178,y-32)],GRID,1)
        c=FINE if n==64 else INK
        fig.text(639,y,n,19,c,700)
        for x,key,kind in ((858,'relative_l2','oil'),(1005,'relative_l2','core'),(1166,'edge_mu_relative','core')):
            v=abs(float(grid[kind,n][0][key]))
            fig.text(x,y,f'{100*v:.3f}%',19,c,600,'end')
    fig.text(632,807,'L² errors use the full pipe and weight each cell by its volume.',16)
    fig.text(632,831,'Edge μ comes from the last core cell at each resolution.',16)
    fig.path([(42,856),(1178,856)],EDGE,1)
    fig.text(42,884,'References combine the transient pipe solution and a steady two-layer stress balance.',16)
    fig.text(1178,884,'SOLAR   /   Rheology',16,NOTE,600,'end')
    fig.save(out)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--read',required=True,type=Path,help='complete rheology study or its two result tables')
    parser.add_argument('--out',required=True,type=Path,help='new SVG file')
    args=parser.parse_args()
    plot(args.read,args.out)
