#!/usr/bin/env python3
"""Verify the capillary pressure jump of two real oil/water pairs without property overrides."""
import argparse
import csv
from datetime import datetime,timezone
import json
import math
from pathlib import Path
import subprocess
import sys

if __package__:
    from .provenance import SOLAR, checked_run, full_history
else:
    from provenance import SOLAR, checked_run, full_history

ROOT = Path(__file__).resolve().parents[2]
REF = {'roth_m50':82.2,'roth_m500':75.2}
R = .001


def evaluate(path,grade,n,device):
    case = json.loads((ROOT/f'cases/drop_{grade}.json').read_text())
    s = checked_run(path, case, device=device, level='coarse' if n==32 else 'medium',
                    blocks=4, shape=(n,1,2*n), spacing=.004/n)
    if s['time'] != .005:
        raise ValueError(f'{path}: drop comparison requires 5 ms')
    oil,water = s['fluids']
    if oil['id'] != grade or water['id'] != 'water' or s['warnings'] or abs(2*s['sigma']/R - REF[grade]) > 1.e-8:
        raise ValueError('unexpected fluid or interface properties')
    history = full_history(path, s)[1:]
    jump = [(float(r['dt'])/s['time'],float(r['pressure1'])-float(r['pressure2'])) for r in history]
    avg = math.fsum(w*q for w,q in jump)
    speed = max(float(r['max_speed']) for r in history) / math.sqrt(s['sigma'] / (water['rho']*R))
    error = abs(avg/REF[grade]-1)
    rms = math.sqrt(math.fsum(w*(q/REF[grade]-1)**2 for w,q in jump))
    drift = s['max_abs_balance1']/s['initial_volume1']
    passed = (error < (.05 if n==32 else .02) and rms<.06 and speed<.05 and drift < (1.e-4 if device=='gpu' else 1.e-6)
              and s['alpha_min']>=-1.e-6 and s['alpha_max']<=1+1.e-6 and abs(s['initial_volume1']/(4*math.pi*R**3/3)-1)<1e-8)
    return dict(grade=grade,nr=n,device=s['device'],steps=s['steps'],rho_oil=oil['rho'],mu_oil=oil['mu'],rho_water=water['rho'],
                mu_water=water['mu'],sigma=s['sigma'],reference_Pa=REF[grade],jump_Pa=avg,relative_error=error,relative_rms=rms,
                max_speed_scaled=speed,relative_drift=drift,pressure_misses=s['pressure_misses'],viscous_misses=s['viscous_misses'],
                passed=passed)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path)
    p.add_argument('--metal',action='store_true')
    p.add_argument('--summary-only',action='store_true')
    a=p.parse_args()
    out=(a.out or ROOT/'runs/oil_drop'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')).resolve()
    if not a.summary_only:
        out.mkdir(exist_ok=False,parents=True)
        for level in ('coarse','medium'):
            subprocess.run([ROOT/'mesh/bin/box','oil_drop',level,out/'grids','--size','.004','.008','--cells','32','64',
                            '--blocks','2','2','--side','xmin=AXIS','--side','xmax=SLIP_WALL',
                            '--side','zmin=SLIP_WALL','--side','zmax=SLIP_WALL'],check=True)
            subprocess.run([ROOT/'mesh/bin/check',out/'grids/oil_drop'/level],stdout=subprocess.DEVNULL,check=True)
    rows = []
    checks = []
    for grade in REF:
        for device,n in [('cpu',32),('cpu',64)]+([('gpu',64)] if a.metal else []):
            folder = out/f'{grade}_{device}_{n}'
            if not a.summary_only:
                level = 'coarse' if n==32 else 'medium'
                with (out/(folder.name+'.log')).open('w') as log:
                    subprocess.run([*SOLAR,'--case',ROOT/f'cases/drop_{grade}.json','--grid',out/'grids/oil_drop'/level,
                                    '--out',folder,'--device',device],check=True,stdout=log)
            row = evaluate(folder,grade,n,device)
            if device == 'gpu':
                checks.append(abs(row['jump_Pa']-rows[-1]['jump_Pa'])/REF[grade]<.0025)
            elif n==64:
                checks.append(row['relative_error']<rows[-1]['relative_error'])
            rows.append(row)
            checks.append(row['passed'])
            print(grade,n,device,'%.6f Pa, error %.3g, peak nondimensional speed %.3g' %
                  (row['jump_Pa'],row['relative_error'],row['max_speed_scaled']),flush=True)
    with (out/'oil_drop.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        for row in rows:
            w.writerow({k:format(v,'.11g') if isinstance(v,float) else v for k,v in row.items()})
    print('Checked',len(checks),'limits and trends,',checks.count(False),'failed')
    return int(not all(checks))


if __name__=='__main__':
    sys.exit(main())
