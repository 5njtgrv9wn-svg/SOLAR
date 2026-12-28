#!/usr/bin/env python3
"""Verify static capillary balance for both orders of every catalog pair."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

if __package__:
    from .memory import read_grid
    from .oil_drop import R, REF
    from .provenance import DATABASE, ROOT, SOLAR, checked_run, full_history
    from .snapshots import check
else:
    from memory import read_grid
    from oil_drop import R, REF
    from provenance import DATABASE, ROOT, SOLAR, checked_run, full_history
    from snapshots import check

sys.path.insert(0,str(ROOT))
from fluids.tools.catalog import drop_case
from fluids import api


SHAPE = (32,1,64)
H = .004/32
VOLUME = 4*math.pi*R**3/3
CYLINDER = math.pi*.004**2*.008
FLAGS = ['--size','.004','.008','--cells','32','64','--blocks','2','2',
         '--side','xmin=AXIS','--side','xmax=SLIP_WALL','--side','zmin=SLIP_WALL','--side','zmax=SLIP_WALL']
BACKEND = {'cpu': ('cpu','double'), 'gpu': ('metal','single')}
FIELDS = ('inside outside T_K device precision nr nz rho_inside mu_inside rho_outside mu_outside sigma '
          'reference_Pa steps jump_Pa relative_error relative_mae relative_rms speed_scale_m_s max_speed_m_s '
          'max_speed_scaled initial_relative_error relative_drift relative_budget alpha_min alpha_max '
          'max_abs_inflow_m3 pressure_misses viscous_misses peak_pressure_residual peak_viscous_residual '
          'warnings cpu_jump_difference passed issues').split()


def design(metal):
    pairs = sorted(api.list_pairs(data=DATABASE))
    check(len(pairs)==len(set(pairs))==11 and all(a<b for a,b in pairs),
          'expected the 11 distinct catalog pairs')
    for device in (('cpu','gpu') if metal else ('cpu',)):
        for a,b in pairs:
            yield a,b,device
            yield b,a,device


def specification(inside,outside):
    case = drop_case(inside,outside)
    T = 293.15 if inside in REF or outside in REF else 298.15
    initial = dict(background=outside,velocity=[0,0,0],pressure=0,
                   shapes=[dict(type='sphere',fluid=inside,center=[0,0,.004],radius=R)])
    check(case['name']=='pair_'+inside+'__'+outside and case['fluids']==[inside,outside]
          and case['mode']=='lowspeed' and case['axisymmetric'] and case['grid']=='oil_drop'
          and case['initial']==initial and case['T']==T and case['p_abs']==101325
          and case['gravity']==[0,0,0] and case['t_end']==.005 and case['cfl']==.35
          and case['capillary_factor']==.4 and case['output']['every']==.001
          and case['output'].get('history_every',1)==1 and not case.get('boundaries')
          and not {'overrides','sigma','transport_only','tolerance','dt_max'}.intersection(case),
          'catalog case differs from the static sphere protocol')
    return case


def verify_grid(grid):
    meta = json.loads((grid/'grid.json').read_text())
    axes = {}
    shape,blocks,patches = read_grid(grid,lines=axes)
    check(meta['command'].split()==['box','oil_drop','coarse',*FLAGS] and shape==SHAPE
          and blocks==[(16,1,32)]*4 and patches==16, 'different oil_drop mesh recipe or layout')
    # The radial block index advances first. Map faces 1/2, 3/4, 5/6 bound z, r, y.
    def face(b,side):
        extent = ('1 17 1 2','1 2 1 33','1 33 1 17')[(side-1)//2]
        return f'{b} {side} {extent}'
    header,expected = ['4'],[]
    for b in range(1,5):
        header.append(f'{b} 17 2 33')
        expected.extend(['Symmetry-Y '+face(b,5),'Symmetry-Y '+face(b,6),
                         'AXIS '+face(b,3) if b%2 else 'SLIP_WALL '+face(b,4),
                         'SLIP_WALL '+face(b,1 if b<=2 else 2)])
        if b%2:
            expected.append(f'ONE_TO_ONE {face(b,4)} {face(b+1,3)} FALSE')
        if b<=2:
            expected.append(f'ONE_TO_ONE {face(b,2)} {face(b+2,1)} FALSE')
    lines = [' '.join(r.partition('#')[0].split()) for r in (grid/'grid.nmf').read_text().splitlines()]
    rows = [r for r in lines if r]
    check(rows[:5]==header and sorted(rows[5:])==sorted(expected), 'unexpected boundary map or joins')
    return axes


def solve(base,case,device):
    name = case['name']
    group,precision = BACKEND[device]
    source = base/(name+'.json')
    if device=='cpu':
        source.write_text(json.dumps(case,indent=2)+'\n')
    folder = base/group/name
    with folder.with_suffix('.log').open('x') as log:
        job = subprocess.run([*SOLAR,'--case',source,'--grid',base/'grids/oil_drop/coarse',
                              '--device',device,'--precision',precision,'--out',folder],
                             stdout=log,stderr=subprocess.STDOUT)
    if job.returncode:
        failure = dict(case=case,device=device,exit_code=job.returncode)
        folder.with_suffix('.failure.json').write_text(json.dumps(failure,indent=2)+'\n')


def metrics(status,history,reference):
    """Use right-endpoint pressures at every positive step, as in the oil_drop benchmark."""
    rows = [{k:float(v) for k,v in r.items() if v!=''} for r in history]
    initial = status['initial_volume1']
    check(initial>0 and status['closed'] and status['frames']==6, 'invalid volume or drop setup')
    check(rows[0]['pressure1']==rows[0]['pressure2']==rows[0]['max_speed']==rows[0]['dt']==0,
          'expected a stationary drop starting at zero gauge pressure')
    check(status['net_volume_in1']==rows[-1]['inflow1'], 'inconsistent net volume transfer')
    for i,r in enumerate(rows):
        check(abs((r['volume1']+r['volume2'])/CYLINDER-1)<=1e-10
              and r['balance1']==r['volume1']-initial-r['inflow1']
              and status['alpha_min']<=r['alpha_min']<=r['alpha_max']<=status['alpha_max']
              and r['max_speed']>=0, f'inconsistent phase history at step {i}')
    tol = 1e-9 if status['device']=='cpu' else 2e-5
    for key in ('pressure','viscous'):
        residuals = [r[key+'_residual'] for r in rows[1:]]
        check(min(residuals)>=0 and max(residuals)==status['peak_'+key+'_residual']
              and sum(v>tol for v in residuals)==status[key+'_misses'],
              f'{key} tolerance record differs from history')
    speed = max(r['max_speed'] for r in rows)
    scale = math.sqrt(status['sigma']/(max(f['rho'] for f in status['fluids'])*R))
    values = dict(steps=status['steps'],max_speed_m_s=speed,speed_scale_m_s=scale,max_speed_scaled=speed/scale,
                  initial_relative_error=abs(initial/VOLUME-1),
                  relative_drift=max(abs(r['volume1']-initial) for r in rows)/initial,
                  relative_budget=status['max_abs_balance1']/initial,
                  max_abs_inflow_m3=max(abs(r['inflow1']) for r in rows),warnings=len(status['warnings']))
    for key in ('alpha_min','alpha_max','pressure_misses','viscous_misses',
                'peak_pressure_residual','peak_viscous_residual'):
        values[key] = status[key]
    # A vanished pure-phase sample leaves the pressure columns empty. Never drop that step.
    if all('pressure1' in r and 'pressure2' in r for r in rows[1:]):
        jump = [(r['dt']/status['time'],r['pressure1']-r['pressure2']) for r in rows[1:]]
        mean = math.fsum(w*q for w,q in jump)
        values.update(jump_Pa=mean,relative_error=abs(mean/reference-1),
                      relative_mae=math.fsum(w*abs(q/reference-1) for w,q in jump),
                      relative_rms=math.sqrt(math.fsum(w*(q/reference-1)**2 for w,q in jump)))
    return values


def checks(row,cpu=None):
    gpu = row['device']=='gpu'
    volume_limit = 1e-4 if gpu else 1e-6
    limits = dict(max_speed_scaled=.05,initial_relative_error=1e-8,
                  relative_drift=volume_limit,relative_budget=volume_limit)
    issues = []
    if 'jump_Pa' in row:
        limits.update(relative_error=.05,relative_rms=.06)
    else:
        issues.append('missing pressure samples')
    if not -1e-6<=row['alpha_min']<=row['alpha_max']<=1+1e-6:
        issues.append('fraction bounds')
    for key in ('max_abs_inflow_m3','pressure_misses','viscous_misses','warnings'):
        if row[key]!=0:
            issues.append(key)
    if gpu:
        check(cpu and cpu['device']=='cpu' and all(cpu[k]==row[k] for k in ('inside','outside','T_K','reference_Pa')),
              'incorrect CPU reference for ordered pair')
        if 'jump_Pa' not in cpu:
            issues.append('missing CPU jump')
        elif 'jump_Pa' in row:
            row['cpu_jump_difference'] = abs(row['jump_Pa']-cpu['jump_Pa'])/row['reference_Pa']
            limits['cpu_jump_difference'] = .0025
    issues.extend(k for k,limit in limits.items() if not 0<=row[k]<limit)
    row.update(passed=not issues,issues=' / '.join(issues))


def evaluate(base,case,device,axes,cpu=None):
    group,precision = BACKEND[device]
    folder = base/group/case['name']
    inside,outside = case['fluids']
    pair = api.pair(inside,outside,data=DATABASE)
    sigma = pair.sigma(case['T'])
    check(sigma>0 and not pair.clamped,'invalid reference surface tension')
    row = dict(inside=inside,outside=outside,T_K=case['T'],device=device,precision=precision,
               nr=SHAPE[0],nz=SHAPE[2],sigma=sigma,reference_Pa=2*sigma/R)
    marker = folder.with_suffix('.failure.json')
    if marker.exists():
        failure = json.loads(marker.read_text())
        code = failure['exit_code']
        check(failure['case']==case and failure['device']==device and type(code) is int and code!=0,
              f'{marker}: incompatible failure record')
        row.update(passed=False,issues=f'solver exit {code}')
        return row
    s = checked_run(folder,case,device=device,level='coarse',blocks=4,shape=SHAPE,spacing=H)
    check(json.loads((folder/'axes.json').read_text())==axes, f'{folder}: grid differs from saved axes')
    a,b = s['fluids']
    row.update(rho_inside=a['rho'],mu_inside=a['mu'],rho_outside=b['rho'],mu_outside=b['mu'])
    cap = case['capillary_factor']*math.sqrt((a['rho']+b['rho'])*H**3/(4*math.pi*s['sigma']))
    row.update(metrics(s,full_history(folder,s,dt_max=cap),row['reference_Pa']))
    checks(row,cpu)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out',type=Path,help='run the study in a fresh directory')
    mode.add_argument('--read',type=Path,help='recompute scores from a saved series')
    parser.add_argument('--results',type=Path,help='fresh summary directory for --read')
    parser.add_argument('--metal',action='store_true',help='include all Metal single repeats')
    args = parser.parse_args()
    if bool(args.read)!=bool(args.results):
        parser.error('use --read with --results, or --out by itself')
    base = (args.out or args.read).resolve()
    target = args.results.resolve() if args.read else base
    if target.exists():
        parser.error(f'{target} exists, choose a new directory')
    metal = args.metal or (base/'metal').is_dir()
    cases = [(specification(a,b),device) for a,b,device in design(metal)]
    grid = base/'grids/oil_drop/coarse'
    if args.out:
        base.mkdir(parents=True)
        (base/'cpu').mkdir()
        if metal:
            (base/'metal').mkdir()
        subprocess.run([ROOT/'mesh/bin/box','oil_drop','coarse',base/'grids',*FLAGS],check=True)
        subprocess.run([ROOT/'mesh/bin/check',grid],check=True,stdout=subprocess.DEVNULL)
    axes = verify_grid(grid)
    rows,cpu = [],{}
    for case,device in cases:
        print(case['name'],device,flush=True)
        if args.out:
            solve(base,case,device)
        key = tuple(case['fluids'])
        row = evaluate(base,case,device,axes,cpu.get(key))
        if device=='cpu':
            cpu[key] = row
        rows.append(row)
        result = f"{row['jump_Pa']:.6g} Pa" if 'jump_Pa' in row else 'unavailable'
        print(' ',result,row['issues'] or 'pass',flush=True)
    if args.read:
        target.mkdir(parents=True)
    with (target/'pair_drop.csv').open('x',newline='') as stream:
        writer = csv.DictWriter(stream,fieldnames=FIELDS,lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:format(v,'.11g') if isinstance(v,float) else v for k,v in row.items()})
    failures = sum(not r['passed'] for r in rows)
    print(f'{failures} of {len(rows)} runs failed. Results in {target}')
    return int(failures>0)


if __name__=='__main__':
    sys.exit(main())
