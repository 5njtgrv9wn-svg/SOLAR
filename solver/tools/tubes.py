#!/usr/bin/env python3
"""Verify 1-D material interfaces and water-air shock tubes with exact cell averages."""
import argparse
import csv
import json
import math
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

if __package__:
    from .provenance import SOLAR, checked_run
else:
    from provenance import SOLAR, checked_run

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'solver/tests'))
import riemann_reference as oracle

LEVELS = dict(contact=(100,200,400),guisset=(250,500,1000),wong=(300,600,1200))


def location(data, field, level):
    # Interpolate the outermost right-facing jump between adjacent cell centres.
    crossings = []
    for left,right in zip(data,data[1:]):
        a,b = left[field],right[field]
        if a >= level > b:
            crossings.append(left['x'] + (right['x']-left['x'])*(a-level)/(a-b))
    if not crossings:
        raise ValueError('missing '+field+' crossing')
    return crossings[-1]


def solution(path):
    with path.open() as f:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]


def specification(name, order):
    case = json.loads((ROOT/f'cases/{name}.json').read_text())
    case['order'] = order
    case['output']['history_every'] = 1
    return case


def solve(out, name, n, order):
    case = specification(name, order)
    path = out/f'{name}-{n}-p{order}'
    path.mkdir()
    src = path/'input.json'
    src.write_text(json.dumps(case,indent=2)+'\n')
    L = oracle.CASES[name].length
    grid = path/'grids/tube/coarse'
    with (path/'log').open('w') as log:
        subprocess.run([ROOT/'mesh/bin/box','tube','coarse',path/'grids','--size',str(L),str(L/n),
                        '--cells',str(n),'1','--blocks','2','1','--any-count',
                        '--side','xmin=OPEN','--side','xmax=OUTFLOW'],stdout=log,check=True)
        subprocess.run([ROOT/'mesh/bin/check',grid],stdout=log,check=True)
        subprocess.run([*SOLAR,'--case',src,'--grid',grid,'--out',path/'run',
                        '--device','cpu','--precision','double'],stdout=log,check=True)


def contact_density_l1(densities, front, case):
    '''Integrate a piecewise-constant field against the two exact states, splitting the cut cell.'''
    if not densities or not 0 <= front <= case.length:
        raise ValueError("invalid contact geometry")
    h = case.length/len(densities)
    a, b = case.left.rho, case.right.rho
    err = []
    for i, rho in enumerate(densities):
        w = min(1.,max(0.,front/h-i))
        err.append(w*abs(rho-a) + (1-w)*abs(rho-b))
    return h*math.fsum(err)/(a*front + b*(case.length-front))


def compare(out,name,n,order):
    path = out/f'{name}-{n}-p{order}'
    folder = path/'run'
    status = checked_run(folder, specification(name, order), device='cpu', level='coarse',
                         blocks=2, shape=(n,1,1), spacing=oracle.CASES[name].length/n)
    t = status['time']
    goal = .00025 if name=='contact' else .00024
    if abs(t-goal)>1.e-13:
        raise ValueError('wrong tube reference time')
    exact = oracle.Solution(oracle.CASES[name])
    with (path/'exact.csv').open('w') as f:
        exact.write_csv(f,n,t)
    table = solution(folder/'solution.csv')
    ref = solution(path/'exact.csv')
    if len(table)!=n or max(abs(a['x']-b['x']) for a,b in zip(table,ref))>1.e-12:
        raise ValueError('reference and computational grids differ')
    x = exact.summary(t)['x_m']
    def l1(key):
        divisor = n if key=='alpha' else math.fsum(abs(a[key]) for a in ref)
        return math.fsum(abs(a[key]-b[key]) for a,b in zip(table,ref))/divisor
    def linf(key):
        return max(abs(a[key]-b[key]) for a,b in zip(table,ref))/max(abs(a[key]) for a in ref)
    def budget(var):
        b = status['budgets'][var]
        return b['max_abs_balance'] / max(abs(b['initial']),abs(b['inflow']),1.e-20)
    contact = location(table,'alpha',.5)
    info = dict(case=name,n=n,order=order,steps=status['steps'],retries=status['retries'],
                first_order_steps=status['first_order_steps'],repair_patches=status['repair_patches'],
                alpha_min=status['alpha_min'],alpha_max=status['alpha_max'],min_m1=status['min_m1'],min_m2=status['min_m2'],
                min_pressure_Pa=status['min_pressure'],min_c2=status['min_sound_speed_sq'],peak_cfl=status['peak_cfl'],
                contact=contact,contact_error=abs(contact-x['contact']),shock='',shock_error='',
                L1_p=l1('p'),L1_rho=l1('rho'),L1_u=l1('u'),L1_alpha=l1('alpha'),
                Linf_p=linf('p'),Linf_u=linf('u'),mass1=budget('mass1'),mass2=budget('mass2'),
                momentum_x=budget('momentum_x'),energy=budget('energy'),L1_rho_sharp='')
    if name=='contact':
        info['L1_rho_sharp'] = contact_density_l1([r['rho'] for r in table],x['contact'],oracle.CASES[name])
    if name!='contact':
        shock = location(table, 'p', .5*(exact.p+oracle.CASES[name].right.p))
        info.update(shock=shock,shock_error=abs(shock-x['right_shock']))
    if not all(math.isfinite(v) for v in info.values() if isinstance(v,float)):
        raise ValueError('nonfinite metrics')
    return info


def check(row, first):
    name,n,order = row['case'],row['n'],row['order']
    bad = []
    if (row['alpha_min']< -1.e-9 or row['alpha_max']>1+1.e-9 or min(row['min_m1'],row['min_m2'])< -1.e-9
            or row['min_pressure_Pa']<=0 or row['min_c2']<=0 or row['peak_cfl']>.4000001):
        bad.append('admissibility or CFL')
    for var in ('mass1','mass2','momentum_x','energy'):
        if row[var] >= 1.e-9:
            bad.append(var+' budget')
    if order==2 and n==LEVELS[name][-1]:
        if name == 'contact':
            if max(row['Linf_p'],row['Linf_u']) >= 1.e-8 or row['contact_error']>1./n:
                bad.append('moving pressure equilibrium')
        else:
            if max(row['contact_error'], row['shock_error'])>.005:
                bad.append('wave positions')
            for key in ('L1_p','L1_rho','L1_u','L1_alpha'):
                if row[key]>=(.008 if key=='L1_alpha' else .04):
                    bad.append(key)
            for key in ('L1_p','L1_rho'):
                if row[key]>=first[key]:
                    bad.append(key+' refinement trend')
    return [f'{name} N={n} p{order} '+problem for problem in bad]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path)
    parser.add_argument('--summary-only', action='store_true')
    parser.add_argument('--case', choices=LEVELS)
    args=parser.parse_args()
    out = args.out or ROOT/'runs/tubes'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    out=out.resolve()
    if not args.summary_only:
        out.mkdir(exist_ok=False,parents=True)
    print('Study directory:',out)
    results,issues=[],[]
    for name,sizes in LEVELS.items():
        if args.case and name!=args.case:
            continue
        first=None
        for order,n in [(2,n) for n in sizes]+[(1,sizes[-1])]:
            if not args.summary_only:
                solve(out,name,n,order)
            row=compare(out,name,n,order)
            if first is None:
                first=row
            results.append(row)
            issues.extend(check(row,first))
            print('%8s %4d p%d   min p %.4g Pa   patches %4d   L1(p,rho,u,C)  %.3g %.3g %.3g %.3g' %
                  (name,n,order,row['min_pressure_Pa'],row['repair_patches'],row['L1_p'],row['L1_rho'],row['L1_u'],row['L1_alpha']),
                  flush=True)
    with (out/'tubes.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(row),lineterminator='\n')
        w.writeheader()
        for data in results:
            w.writerow({k:format(v,'.11g') if isinstance(v,float) else v for k,v in data.items()})
    print('Outside limits:', ', '.join(issues) if issues else 'none')
    return int(bool(issues))


if __name__=='__main__':
    sys.exit(main())
