#!/usr/bin/env python3
"""Shock / helium-cylinder study. Compares simulated trajectories with six measured speeds."""
import argparse
import array
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
from datetime import datetime, timezone

if __package__:
    from . import shock_tracker
    from .provenance import SOLAR, checked_run
else:
    import shock_tracker
    from provenance import SOLAR, checked_run

ROOT = Path(__file__).resolve().parents[2]
DESIGN = {'coarse': ('coarse', 'cpu'), 'metal': ('coarse', 'gpu'), 'fine': ('medium', 'gpu')}
GEOMETRY = 'shock_bubble'


def compute(base, tag):
    level, device = DESIGN[tag]
    grid = base / 'grids' / GEOMETRY / level
    if not grid.is_dir():
        subprocess.run([ROOT/'mesh/bin/box', GEOMETRY, level, base/'grids', '--size', '.325', '.0445',
                        '--origin', '-.175', '0', '--cells', '650', '89', '--blocks', '2', '1', '--any-count',
                        '--side', 'xmin=OPEN', '--side', 'xmax=OUTFLOW',
                        '--side', 'zmin=SYMMETRY', '--side', 'zmax=SLIP_WALL'], check=True)
        subprocess.run([ROOT/'mesh/bin/check', grid], check=True)
    with (base/(tag+'.log')).open('w') as log:
        subprocess.run([*SOLAR,'--case',ROOT/'cases/shock_bubble.json',
                        '--grid',grid,'--out',base/tag,'--device',device], stdout=log, check=True)


def field(folder, name):
    status = json.loads((folder/'status.json').read_text())
    frame = status['frames'] - 1
    meta = json.loads((folder/('fields_%06d.json' % frame)).read_text())
    if (meta['time'] != status['time'] or meta['step'] != status['steps']
            or meta['shape'][1:] != status['shape'][::-1]
            or meta['fluids'] != [f['id'] for f in status['fluids']]):
        raise ValueError(f'{folder}: final snapshot differs from status')
    n = math.prod(meta['shape'][1:])
    x = array.array('f')
    with (folder/meta['file']).open('rb') as f:
        f.seek(4 * n * meta['variables'].index(name))
        x.fromfile(f,n)
    return x


def compare(folder, tag):
    dest = folder/tag
    level, device = DESIGN[tag]
    scale = 2 if level == 'medium' else 1
    case = json.loads((ROOT/'cases/shock_bubble.json').read_text())
    s = checked_run(dest, case, device=device, level=level, blocks=2,
                    shape=(650*scale, 1, 89*scale), spacing=.0005/scale, x0=-.175)
    if s['time'] != .000304:
        raise ValueError(f'{dest}: shock bubble comparison requires 304 microseconds')
    checks = []
    if not (s['min_pressure'] > 0 and s['min_sound_speed_sq'] > 0 and s['alpha_min'] >= -1e-6
            and s['alpha_max'] <= 1+1e-6 and min(s['min_m1'],s['min_m2']) >= -1e-6):
        checks.append(f'{tag} inadmissible state')
    budget = {}
    for name in ('mass1','mass2','energy'):
        x = s['budgets'][name]
        budget[name] = x['max_abs_balance'] / abs(x['initial'])
        if budget[name] >= (1e-4 if s['precision'] == 'single' else 1e-9):
            checks.append(f'{tag} {name} budget')
    fit = shock_tracker.analyze(*shock_tracker.read_run(dest))
    (dest/'fit.json').write_text(json.dumps(fit,indent=2)+'\n')
    info = dict(series=tag,device=s['device'],cells=s['cells'],blocks=s['blocks'],steps=s['steps'],
                retries=s['retries'],first_order_steps=s['first_order_steps'],min_pressure=s['min_pressure'],
                peak_cfl=s['peak_cfl'],impact_us=fit['impact_s']*1.e6,
                rel_mass1=budget['mass1'],rel_mass2=budget['mass2'],rel_energy=budget['energy'])
    rows = []
    for rec in fit['results']:
        levels = rec.get('level_speeds_m_s', ('','',''))
        issues = ' / '.join(rec['issues'])
        rows.append(dict(series=tag,feature=rec['feature'],target=rec['target_m_s'],tolerance=rec['tolerance_m_s'],
                         level25=levels[0],speed=levels[1],level75=levels[2],samples=rec['samples'],
                         residual_m=rec.get('max_residual_m',''),issues=issues))
        if issues:
            checks.append(tag+' '+rec['feature']+' '+issues)
    print(tag,'speed magnitudes [m/s]',*(round(r['speed'],2) if r['speed'] else '-' for r in rows),flush=True)
    return info,rows,checks


def write(folder,name,rows):
    with (folder/(name+'.csv')).open('w',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:format(v,'.11g') if isinstance(v,float) else v for k,v in row.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path)
    parser.add_argument('--summary-only',action='store_true')
    parser.add_argument('--cpu-only',action='store_true',help='use CPU double on both meshes, omit Metal comparison')
    parser.add_argument('--coarse-only',action='store_true')
    args = parser.parse_args()
    folder = args.out or ROOT/'runs/shock_bubble'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    folder = folder.resolve()
    if not args.summary_only:
        folder.mkdir(parents=True,exist_ok=False)
    print('Study directory:', folder,flush=True)
    if args.cpu_only:
        DESIGN['fine'] = ('medium','cpu')
        del DESIGN['metal']
    if args.coarse_only:
        del DESIGN['fine']
    info, rows, checks = [], [], []
    for name in DESIGN:
        if not args.summary_only:
            compute(folder,name)
        data,speeds,failed = compare(folder,name)
        data.update(parity_speed_max='',pressure_difference='',alpha_difference='')
        if name == 'metal':
            data['parity_speed_max'] = max((abs(a['speed']-b['speed'])/a['target'] for a,b in zip(rows,speeds)
                                           if a['speed'] and b['speed']), default=1.)
            if data['parity_speed_max'] > .02:
                failed.append('CPU/Metal speed difference')
            for var,key in [('p','pressure_difference'),('alpha1','alpha_difference')]:
                coarse,metal = [field(folder/tag,var) for tag in ('coarse','metal')]
                assert len(coarse) == len(metal)
                data[key] = math.fsum(abs(x-y) for x,y in zip(coarse,metal))/math.fsum(map(abs,coarse))
        info.append(data)
        rows.extend(speeds)
        checks.extend(failed)
    write(folder,'shock_bubble',rows)
    write(folder,'shock_bubble_runs',info)
    print('Outside limits:',', '.join(checks) if checks else 'none')
    return int(bool(checks))


if __name__ == '__main__':
    sys.exit(main())
