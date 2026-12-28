#!/usr/bin/env python3
"""Reversible 3D sphere deformation. See docs/research/21-deformation.md."""
import argparse
from array import array
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

if __package__:
    from .memory import read_grid
    from .provenance import ROOT, SOLAR, checked_run
    from .snapshots import FIELDS, check, frame_info
else:
    from memory import read_grid
    from provenance import ROOT, SOLAR, checked_run
    from snapshots import FIELDS, check, frame_info


CASE = ROOT/'cases/deformation.json'
PERIOD = 3.
VOLUME = 4*math.pi*.15**3/3


def design(metal):
    yield 'cpu32', 32, 'cpu'
    if metal:
        for n in (32, 64, 96, 128):
            yield f'metal{n}', n, 'gpu'
    else:
        for n in (64, 96):
            yield f'cpu{n}', n, 'cpu'


def specification(n):
    spec = json.loads(CASE.read_text())
    spec['dt_max'] = 1/(8*n)
    spec['output']['history_every'] = n//4
    return spec


def flags(n):
    args = ['--size', '1', '1', '1', '--cells', *([str(n)]*3), '--blocks', '2', '2', '2']
    for axis in 'xyz':
        for side in ('min', 'max'):
            args += ['--side', axis + side + '=SLIP_WALL']
    return args


def solve(base, tag, n, device):
    root = base/'grids'/str(n)
    grid = root/'deformation/coarse'
    src = base/f'{tag}.json'
    src.write_text(json.dumps(specification(n), indent=2)+'\n')
    with (base/f'{tag}.log').open('w') as log:
        if tag != 'metal32':
            subprocess.run([ROOT/'mesh/bin/box', 'deformation', 'coarse', root, *flags(n)], stdout=log, check=True)
            subprocess.run([ROOT/'mesh/bin/check', grid], stdout=log, check=True)
        subprocess.run([*SOLAR, '--case', src, '--grid', grid, '--device', device,
                        '--out', base/tag], stdout=log, check=True)


def verify_grid(grid, n, axes):
    meta = json.loads((grid/'grid.json').read_text())
    lines = {}
    dims, blocks, patches = read_grid(grid, lines=lines)
    check(meta['command'].split() == ['box', 'deformation', 'coarse', *flags(n)] and dims == (n,)*3
          and blocks == [(n//2,)*3]*8 and patches == 24 and axes == lines, 'different mesh recipe or layout')
    # In neutral-map order the low faces are z, x and y. Blocks run x fastest.
    last = n//2+1
    def face(block, side):
        return f'{block} {side} 1 {last} 1 {last}'
    header, expected = ['8'], []
    for block in range(1, 9):
        header.append(f'{block} {last} {last} {last}')
        for side, stride in ((1,4), (3,1), (5,2)):
            high = bool((block-1) & stride)
            expected.append('SLIP_WALL '+face(block, side+high))
            if not high:
                expected.append(f'ONE_TO_ONE {face(block,side+1)} {face(block+stride,side)} FALSE')
    rows = [' '.join(r.partition('#')[0].split()) for r in (grid/'grid.nmf').read_text().splitlines()]
    rows = [r for r in rows if r]
    check(rows[:9] == header and sorted(rows[9:]) == sorted(expected), 'unexpected exterior faces or joins')


def history(rows, status, n):
    dt = 1/(8*n)
    check(status['steps'] == 24*n and status['frames'] == 9 and len(rows) == 97,
          'wrong step count, history or frame cadence')
    initial = status['initial_volume1']
    check(initial > 0 and rows[0]['volume1'] == initial and rows[0]['max_speed'] > 0,
          'invalid initial volume or velocity')
    peak, drift, phase = 0., 0., 0.
    for j, r in enumerate(rows):
        t = j/32
        check(all(math.isfinite(v) for v in r.values()) and r['step'] == j*(n//4)
              and abs(r['time']-t) < 1e-13 and abs(r['dt']-(dt if j else 0)) < 1e-13,
              f'wrong time or invalid data in sample {j}')
        check(abs(r['volume1']+r['volume2']-1) < 1e-9 and r['inflow1'] == 0
              and r['balance1'] == r['volume1']-initial, f'inconsistent phase budget at sample {j}')
        check(status['alpha_min'] <= r['alpha_min'] <= r['alpha_max'] <= status['alpha_max']
              and 0 <= r['max_divergence'] <= status['peak_divergence']
              and r['pressure_iterations'] == r['viscous_iterations'] == 0,
              f'inconsistent transport diagnostics at sample {j}')
        peak = max(peak, abs(r['balance1']))
        drift = max(drift, abs(r['volume1']/initial-1))
        phase = max(phase, abs(r['max_speed']/rows[0]['max_speed'] - abs(math.cos(math.pi*t/PERIOD))))
    check(status['net_volume_in1'] == 0 and rows[-1]['balance1'] == status['balance1']
          and peak == status['max_abs_balance1'], 'saved budgets disagree with status')
    return dict(initial_volume=initial, initial_error=abs(initial/VOLUME-1),
                signed_drift=rows[-1]['volume1']/initial-1, peak_drift=drift,
                peak_budget=peak/initial, speed_phase_error=phase)


def coefficients(n):
    """Independent trigonometric form of exact normal face averages, paired at cell centres."""
    h = math.pi/n
    s = [math.sin((2*i+1)*h)*math.sin(h)/h for i in range(n)]
    b = [.5*(1-math.cos((2*i+1)*h)*math.cos(h)) for i in range(n)]
    return s, b


def velocity_error(values, component, n, t):
    s, b = coefficients(n)
    x, y, z = ((b,s,s), (s,b,s), (s,s,b))[component]
    scale = (2,-1,-1)[component]*math.cos(math.pi*t/PERIOD)
    peak = 0.
    for k, zk in enumerate(z):
        for j, yj in enumerate(y):
            start = (k*n+j)*n
            coeff = scale*yj*zk
            peak = max(peak, max(abs(u-coeff*xi) for u, xi in zip(values[start:start+n], x)))
    return peak


def field(raw, n, t):
    count = n**3
    peak = 0.
    with raw.open('rb') as stream:
        for name in FIELDS['lowspeed']:
            values = array('f')
            values.fromfile(stream, count)
            if sys.byteorder != 'little':
                values.byteswap()
            check(all(map(math.isfinite, values)), f'{raw}: nonfinite {name}')
            if name == 'alpha1':
                c = values
                check(min(c) >= -1e-6 and max(c) <= 1+1e-6, f'{raw}: unbounded fraction')
            elif name == 'alpha2':
                check(all(abs(a+b-1) <= 1e-6 for a,b in zip(c,values)), f'{raw}: inconsistent fractions')
            elif name in 'uvw':
                peak = max(peak, velocity_error(values, 'uvw'.index(name), n, t))
            else:
                check(min(values) == max(values) == int(name == 'active'), f'{raw}: invalid {name}')
    return c, peak


def l1(a, b):
    check(len(a) == len(b), 'different field sizes')
    return math.fsum(abs(x-y) for x,y in zip(a,b))/len(a)


def exchange(c, n):
    total = 0.
    for k in range(n):
        for j in range(k):
            a, b = n*(k*n+j), n*(j*n+k)
            total += sum(abs(x-y) for x,y in zip(c[a:a+n], c[b:b+n]))
    return 2*total/len(c)


def moments(c, n):
    """Cell-centre quadrature of centroid and of an invariant of the deformation field."""
    total = math.fsum(c)
    check(total > 0, 'empty transported phase')
    g = [math.sin(math.pi*(i+.5)/n)**2 for i in range(n)]
    x = y = z = invariant = 0.
    for index, value in enumerate(c):
        if value:
            k, rem = divmod(index,n*n)
            j, i = divmod(rem,n)
            x += value*(i+.5)
            y += value*(j+.5)
            z += value*(k+.5)
            invariant += value*g[i]*g[j]*g[k]
    return dict(volume=total/n**3, x=x/(n*total), y=y/(n*total), z=z/(n*total), invariant=invariant/total)


def topology(c, n, level):
    """Sensitivity to a display threshold, using six-connected cells with no wrapping."""
    present = {i for i,a in enumerate(c) if a >= level}
    missed = math.fsum(a for a in c if a < level)/math.fsum(c)
    count = 0
    while present:
        todo = [present.pop()]
        count += 1
        while todo:
            i = todo.pop()
            for step in (1,n,n*n):
                x = (i//step) % n
                if x and i-step in present:
                    present.remove(i-step)
                    todo.append(i-step)
                if x+1 < n and i+step in present:
                    present.remove(i+step)
                    todo.append(i+step)
    return missed, count


def assess(base, tag, n, device):
    spec, folder = specification(n), base/tag
    status = checked_run(folder, spec, device=device, level='coarse', blocks=8, shape=(n,)*3, spacing=1/n)
    verify_grid(base/'grids'/str(n)/'deformation/coarse', n, json.loads((folder/'axes.json').read_text()))
    with (folder/'history.csv').open() as stream:
        samples = [{k: float(v) for k,v in r.items() if v} for r in csv.DictReader(stream)]
    diagnostics = history(samples, status, n)
    frames, saved = [], []
    for i in range(9):
        raw, t, step = frame_info(folder, status, i, FIELDS['lowspeed'])
        sample = samples[12*i]
        check(t == sample['time'] and step == sample['step'], f'{raw}: frame time differs from history')
        c, err = field(raw, n, t)
        m = moments(c, n)
        check(abs(m['volume']/sample['volume1']-1) <= 1e-6 and abs(m['z']-sample['centroid_z']) <= 1e-6,
              f'{raw}: frame volume or centroid differs from history')
        if i == 0:
            v0 = m['volume']
        if i <= 4:
            saved.append(c)
        rev = l1(saved[8-i], c)/v0 if i > 4 else ''
        if i == 4:
            below20, components20 = topology(c,n,.2)
            below50, components50 = topology(c,n,.5)
        frames.append(dict(series=tag, n=n, step=step, time_s=t, **m, velocity_error=err,
                           from_initial=l1(c,saved[0])/v0 if i else 0., reversal=rev,
                           exchange_yz=exchange(c,n)/v0))
    row = dict(series=tag, device=device, precision=status['precision'], n=n, cells=n**3, blocks=status['blocks'],
               steps=status['steps'], dt=spec['dt_max'], **diagnostics,
               alpha_min=status['alpha_min'], alpha_max=status['alpha_max'],
               divergence_dt=status['peak_divergence']*spec['dt_max'],
               velocity_error=max(f['velocity_error'] for f in frames),
               centroid_error=max(abs(frames[0][k]-.35) for k in 'xyz'),
               E1=l1(c,saved[0]), E2=frames[-1]['from_initial'], E3=(frames[-1]['volume']-v0)/v0,
               mid_displacement=frames[4]['from_initial'], mid_below20=below20, mid_below50=below50,
               mid_components20=components20, mid_components50=components50,
               peak_exchange_yz=max(f['exchange_yz'] for f in frames),
               peak_interior_reversal=max(f['reversal'] for f in frames[5:8]),
               invariant_change=max(abs(f['invariant']-frames[0]['invariant']) for f in frames),
               order='', overall_order='', cpu_mid='', cpu_final='')
    return row, frames, (saved[4], c) if n == 32 else None


def rate(old, new):
    check(old['device'] == new['device'] and old['n'] < new['n'], 'require finer grid on same device')
    if old['E1'] <= 0 or new['E1'] <= 0:
        return ''
    return math.log(old['E1']/new['E1'])/math.log(new['n']/old['n'])


def checks(row, previous, coarse, cpu=None, metal=None):
    n = row['n']
    gpu = row['device'] == 'gpu'
    volume_tol = 2e-5 if gpu else 1e-10
    limits = dict(initial_error=1e-6, peak_drift=volume_tol, peak_budget=volume_tol,
                  divergence_dt=1e-6 if gpu else 1e-11, speed_phase_error=1e-6,
                  velocity_error=1e-6, centroid_error=.25/n, E1=.018*(32/n)**1.25)
    issues = []
    if n == 32 and gpu:
        row['cpu_mid'], row['cpu_final'] = [l1(a,b)/VOLUME for a,b in zip(cpu,metal)]
        limits.update(cpu_mid=.1, cpu_final=.1)
    if n > 32:
        row['order'] = rate(previous,row)
        row['overall_order'] = rate(coarse,row)
        if row['order'] == '' or row['order'] <= 0:
            issues.append('nondecreasing return error')
        if n == (128 if gpu else 96) and (row['overall_order'] == '' or row['overall_order'] < .8):
            issues.append('overall rate')
    if not (-1e-6 <= row['alpha_min'] <= row['alpha_max'] <= 1+1e-6):
        issues.append('bounds')
    if row['mid_displacement'] < 1:
        issues.append('insufficient deformation')
    issues.extend(k for k,v in limits.items() if not 0 <= row[k] <= v)
    row['issues'] = ' / '.join(issues)
    row['passed'] = not issues


def write(path, rows):
    with path.open('x', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(v,'.11g') if isinstance(v,float) else v for k,v in row.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out', type=Path, help='run the study in a new directory')
    mode.add_argument('--read', type=Path, help='rescore an archived study without solving')
    parser.add_argument('--results', type=Path, help='new summary directory for --read')
    parser.add_argument('--metal', action='store_true', help='CPU 32 plus Metal 32/64/96/128 instead of CPU 32/64/96')
    args = parser.parse_args()
    if bool(args.read) != bool(args.results):
        parser.error('use --read with --results, or --out by itself')
    base = (args.out or args.read).resolve()
    target = args.results.resolve() if args.read else base
    if target.exists():
        parser.error(f'{target} exists, choose a new directory')
    if args.out:
        base.mkdir(parents=True)
    metal = args.metal or (base/'metal32').is_dir()
    rows, frames = [], []
    previous = coarse = cpu = None
    for tag, n, device in design(metal):
        print(tag, n**3, 'cells', flush=True)
        if args.out:
            solve(base, tag, n, device)
        row, series, fields = assess(base, tag, n, device)
        if n == 32:
            coarse = row
        if tag == 'cpu32':
            cpu = fields
        checks(row, previous, coarse, cpu, fields)
        previous = row
        rows.append(row)
        frames.extend(series)
        print(f"  E1 {row['E1']:.6g}  peak drift {row['peak_drift']:.3g}  {row['issues'] or 'pass'}", flush=True)
    if args.read:
        target.mkdir(parents=True)
    write(target/'deformation.csv', rows)
    write(target/'deformation_frames.csv', frames)
    print('Results', target)
    return int(any(not r['passed'] for r in rows))


if __name__ == '__main__':
    sys.exit(main())
