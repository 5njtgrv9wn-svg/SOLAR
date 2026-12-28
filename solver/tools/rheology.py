#!/usr/bin/env python3
"""Run the pipe cases through SOLAR and check independent analytical profiles."""
import argparse
import csv
import json
import math
from pathlib import Path
from statistics import mean
import struct
import subprocess
import sys

if __package__:
    from .provenance import SOLAR, checked_run, full_history
else:
    from provenance import SOLAR, checked_run, full_history

ROOT = Path(__file__).resolve().parents[2]
R, A, G, LENGTH = .01, .005, .2, .0025
LEVEL = {16:'coarse',32:'medium',64:'fine'}
# Published fit (not read from the solver's table). See 07-rheology.md.
MU0, MUINF, RELAX, N = 4.5, .0002, 18., .36
GMIN, GMAX = .01, 1000.


def bisect(fun, lo, hi):
    left = fun(lo)
    if not left * fun(hi) <= 0:
        raise ValueError('Root not bracketed')
    for _ in range(65):
        mid = .5*(lo+hi)
        if fun(mid)*left <= 0:
            hi = mid
        else:
            lo = mid
    return .5*(lo+hi)


def bessel(order, x):
    """J0 and J1 by their convergent series. Only x in [0,12] is needed."""
    term = (x/2)**order
    terms = [term]
    for k in range(1,55):
        term *= -x*x/(4*k*(k+order))
        terms.append(term)
    return math.fsum(terms)


ROOTS = [bisect(lambda x:bessel(0,x),a,a+1) for a in (2,5,8,11)]


def oil_velocity(r):
    nu, t = 97.7/977, .0002
    x = r/R
    decay = sum(math.exp(-q*q*nu*t/R**2)*bessel(0,q*x)/(q**3*bessel(1,q)) for q in ROOTS)
    return G*R**2/(4*nu)*(1-x*x-8*decay)


def viscosity(rate):
    rate = min(max(GMIN,rate),GMAX)
    return MUINF+(MU0-MUINF)*(1+(RELAX*rate)**2)**((N-1)/2)


def integral(stress):
    """Integral from 0 to stress of rate(tau) d tau by inverting Carreau."""
    if stress == 0:
        return 0.
    rate = bisect(lambda g:g*viscosity(g)-stress,0.,GMAX)
    if rate <= GMIN:
        return .5*stress*rate

    def primitive(g):
        x = math.log1p((RELAX*g)**2)
        return .5*MUINF*g*g+(MU0-MUINF)*math.expm1(.5*(N+1)*x)/(RELAX**2*(N+1))
    return rate*stress-(.5*viscosity(GMIN)*GMIN**2+primitive(rate)-primitive(GMIN))


def core_velocity(r):
    rho_core, rho_oil, mu_oil = 1000., 975., 9.75
    point = max(r,A)
    annulus = G/(2*mu_oil)*(.5*rho_oil*(R*R-point*point)+(rho_core-rho_oil)*A*A*math.log(R/point))
    if r>=A:
        return annulus
    slope = .5*G*rho_core
    return annulus+(integral(slope*A)-integral(slope*r))/slope


def norm(x, reference, n):
    # Cell volume is proportional to the centre radius on these uniform grids.
    num = math.fsum((j%n+.5)*(a-b)**2 for j,(a,b) in enumerate(zip(x,reference)))
    den = math.fsum((j%n+.5)*b*b for j,b in enumerate(reference))
    return math.sqrt(num/den)


def edge_shear(velocity, n):
    """Final axial profile, last core cell. Compare with the exact local stress."""
    j, h = n//2-1, R/n
    r = (j+.5)*h
    tau = .5*1000*G*r
    exact = bisect(lambda g:g*viscosity(g)-tau,0.,GMAX)
    u = [mean(velocity[i::n]) for i in (j-2,j-1,j)]
    near, far = (u[1]-u[2])/h, (u[0]-u[1])/h
    approx = min(max(1.5*near-.5*far,0.),2*max(near,0.))
    return dict(core_edge_m=r,edge_rate_s_inv=approx,edge_exact_s_inv=exact,
                edge_mu_relative=viscosity(approx)/viscosity(exact)-1)


def load_json(file):
    return json.loads(file.read_text())


def specification(kind, steps):
    case = load_json(ROOT/f'cases/rheology_{kind}.json')
    case['dt_max'] = case['t_end']/steps
    return case


def read_run(folder, kind, n, count, device):
    s = checked_run(folder, specification(kind, count), device=device, level=LEVEL[n],
                    blocks=1, shape=(n, 1, n//4), spacing=R/n)
    if s['steps'] != count or not s['axisymmetric']:
        raise ValueError('Incomplete job or adaptive time step changed this test')
    meta = load_json(sorted(folder.glob('fields_*.json'))[-1])
    _,nz,ny,nx = meta['shape']
    if nx!=n or ny!=1 or nz!=n//4 or s['shape']!=[nx,ny,nz]:
        raise ValueError('Incompatible pipe grid')
    size = nx*nz
    field = (folder/meta['file']).read_bytes()
    def plane(name):
        return struct.unpack_from(f'<{size}f',field,4*size*meta['variables'].index(name))
    velocity = plane('w')
    alpha = plane('alpha1')
    exact = core_velocity if kind=='core' else oil_velocity
    profile = [exact((i+.5)*R/n) for i in range(n)]
    radius = A if kind=='core' else R
    volume = math.pi*radius**2*LENGTH
    volume_error = max(abs(s['initial_volume1']/volume-1),s['max_abs_balance1']/volume)
    history = full_history(folder, s)
    drift = abs(float(history[-11]['max_speed'])/float(history[-1]['max_speed'])-1) if count>10 else None
    err = norm(velocity,profile*nz,n)
    passed = (s['alpha_min']>=-1e-6 and s['alpha_max']<=1+1e-6 and
              volume_error<1e-6 and s['peak_divergence']<1e-5 and
              all(abs(v-float((j%n+.5)*R/n<radius))<1e-6 for j,v in enumerate(alpha)))
    edge = dict(core_edge_m='',edge_rate_s_inv='',edge_exact_s_inv='',edge_mu_relative='')
    if kind=='core':
        edge = edge_shear(velocity,n)
        if n==64:
            passed &= abs(edge['edge_mu_relative']) < .1665
        passed &= (GMIN<s['peak_shear']<GMAX and drift<.001
                   and s['fluids'][0]['mu_model']=='carreau_yasuda'
                   and s['fluids'][0]['table_relative_error']<.001)
    row = dict(case=kind,nr=n,nz=nz,steps=count,dt=s['time']/count,device=device,
               precision=s['precision'],relative_l2=err,order='',relative_difference='',
               relative_volume_error=volume_error,peak_divergence_s_inv=s['peak_divergence'],
               last_ten_step_speed_change=drift if kind=='core' else '',
               max_speed_m_s=max(velocity),reference_max_m_s=max(profile),
               peak_shear_s_inv=s['peak_shear'] if kind=='core' else '',
               table_error=s['fluids'][0]['table_relative_error'] if kind=='core' else '',
               peak_viscous_residual=s['peak_viscous_residual'],viscous_misses=s['viscous_misses'],
               pressure_misses=s['pressure_misses'],passed=passed,**edge)
    return row,velocity,profile


def write(file,rows):
    with file.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:format(v,'.10g') if isinstance(v,float) else v for k,v in row.items()})


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True,help='new directory for jobs, profiles and results')
    parser.add_argument('--metal',action='store_true',help='include both Metal comparisons')
    parser.add_argument('--study',choices=('all','oil','core'),default='all')
    args=parser.parse_args()
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    grid=out/'grids/rheology_pipe'
    subprocess.run([ROOT/'mesh/bin/box',grid.name,'all',grid.parent,'--size','.01','.0025',
                        '--cells','16','4','--side','xmin=AXIS','--side','zmin=PERIODIC','--any-count'],check=True)
    rows,profiles=[],[]
    def run(kind,study,n,steps,device='cpu'):
        key=f'{kind}_{study}_{n}_{steps}_{device}'
        case=specification(kind,steps)
        config=out/(key+'.json')
        config.write_text(json.dumps(case,indent=2)+'\n')
        folder=out/key
        result=subprocess.run([*SOLAR,'--case',config,'--grid',grid/LEVEL[n],
                    '--out',folder,'--device',device,
                    '--precision','single' if device=='gpu' else 'double'],text=True,capture_output=True)
        (out/(key+'.log')).write_text(result.stdout+result.stderr)
        if result.returncode:
            raise RuntimeError(key+' '+result.stderr)
        row,vel,reference=read_run(folder,kind,n,steps,device)
        print(key,'relative L2',format(row['relative_l2'],'.6g'),'residual misses',row['viscous_misses'],flush=True)
        row['study']=study
        rows.append(row)
        for i,ref in enumerate(reference):
            profiles.append(dict(run=key,radius_m=(i+.5)*R/n,reference_m_s=ref,computed_m_s=mean(vel[i::n])))
        return row,vel

    def sequence(kind,study,spec,threshold,order):
        last=None
        for n,steps in spec:
            row,vel=run(kind,study,n,steps)
            if last:
                ratio=steps/last['steps'] if study=='time' else n/last['nr']
                row['order']=math.log(last['relative_l2']/row['relative_l2'])/math.log(ratio)
                row['passed'] &= row['order']>0 and row['order']>=order
            last=row
        last['passed'] &= last['relative_l2']<threshold
        return vel

    def compare(kind,base,steps,device):
        row,vel=run(kind,'backend' if device=='gpu' else 'time',64,steps,device)
        row['relative_difference']=norm(vel,base,64)
        row['passed'] &= row['relative_difference']<(.005 if device=='gpu' else .003)
        if device=='gpu':
            row['passed'] &= row['relative_l2']<(.005 if kind=='oil' else .04)

    if args.study in ('all','oil'):
        oil=sequence('oil','grid',[(16,16),(32,64),(64,256)],.003,1.6)
        sequence('oil','time',[(64,8),(64,16),(64,32)],.02,.8)
        if args.metal:
            compare('oil',oil,256,'gpu')
    if args.study in ('all','core'):
        core=sequence('core','grid',[(16,200),(32,200),(64,200)],.04,0)
        compare('core',core,400,'cpu')
        if args.metal:
            compare('core',core,200,'gpu')
    write(out/'rheology.csv',rows)
    write(out/'rheology_profiles.csv',profiles)
    print(out/'rheology.csv')
    return int(any(not row['passed'] for row in rows))


if __name__=='__main__':
    sys.exit(main())
