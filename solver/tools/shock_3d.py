#!/usr/bin/env python3
"""Verify 3D helium–air contacts and shocks under cyclic coordinate permutations."""
import argparse
from array import array
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

if __package__:
    from .provenance import ROOT, SOLAR, checked_run
    from .snapshots import FIELDS, check, frame_info
else:
    from provenance import ROOT, SOLAR, checked_run
    from snapshots import FIELDS, check, frame_info

sys.path.insert(0, str(ROOT / 'solver/tests'))
import riemann_reference as oracle

N, NY, NZ = 192, 8, 12
H, X0, END = 1 / N, 7 / 16, 320e-6
V, W = 37., -19.
CASES = {
    'contact': (oracle.State(.16, 0, 250, 1e5, 1), oracle.State(0, 1.2, 250, 1e5, 0)),
    'shock': (oracle.State(.64, 0, 0, 4e5, 1), oracle.State(0, 1.2, 0, 1e5, 0)),
}
CONSERVED = ('mass1', 'mass2', 'momentum_x', 'momentum_y', 'momentum_z', 'energy')


def rotate(v, axis):
    """Map (normal, tangent 1, tangent 2) onto the global xyz axes."""
    return list(v[-axis:] + v[:-axis])


def specification(name, axis):
    def state(w):
        return dict(m1=w.m1, m2=w.m2, alpha1=w.alpha, pressure=w.p,
                    velocity=rotate((w.u, V, W), axis))
    left, right = CASES[name]
    cut = dict(type='halfspace', point=rotate((X0, 0, 0), axis), normal=rotate((1, 0, 0), axis))
    grid = 'shock_3d_' + 'xyz'[axis]
    return dict(name=grid + '_' + name, mode='compressible', grid=grid, order=2, cfl=.4,
                fluids=['helium', 'air'], t_end=END, output=dict(every=END/2, history_every=1),
                initial=dict(background=state(right), regions=[dict(shape=cut, state=state(left))]))


def make_grid(base, grid, shape, axis):
    n, t1, t2 = rotate('xyz', -axis)
    with (base / (grid.name + '.log')).open('w') as log:
        subprocess.run([ROOT/'mesh/bin/box', grid.name, 'coarse', base/'grids',
                        '--size', *(str(i*H) for i in shape), '--cells', *map(str, shape),
                        '--blocks', '2', '2', '2', '--any-count',
                        '--side', n+'min=OPEN', '--side', n+'max=OUTFLOW',
                        '--side', t1+'min=PERIODIC', '--side', t2+'min=PERIODIC'],
                       stdout=log, check=True)
        subprocess.run([ROOT/'mesh/bin/check', grid/'coarse'], stdout=log, check=True)


def extend(q, axis):
    """Add transverse contributions to a 1D state or flux, then rotate."""
    m1, m2, j, energy = q
    mass = m1 + m2  # density for a state, total mass flux for a flux
    return m1, m2, *rotate((j, mass*V, mass*W), axis), energy + .5*mass*(V*V + W*W)


def budgets(folder, status, case, axis):
    with (folder/'history.csv').open() as stream:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    check(len(rows) == status['steps']+1 and rows[-1]['time'] == END, f'{folder}: incomplete history')
    previous = 0
    for i, row in enumerate(rows):
        check(all(map(math.isfinite, row.values())) and row['step'] == i
              and (row['time'] > previous if i else row['time'] == 0)
              and abs(row['time']-previous-row['dt']) <= END*1e-13, f'{folder}: bad step {i}')
        previous = row['time']
    area = NY*NZ*H**2
    ul, ur = (extend(case.conserved(w), axis) for w in (case.left, case.right))
    fl, fr = (extend(case.flux(w), axis) for w in (case.left, case.right))
    residual = analytic = 0.
    for key, a, b, l, r in zip(CONSERVED, ul, ur, fl, fr):
        initial = area * (X0*a + (1-X0)*b)
        rate = area * (l-r)
        scale = max(abs(initial), abs(END*rate))
        check(all(row[key] - rows[0][key] - row['inflow_'+key] == row['balance_'+key] for row in rows),
              f'{folder}: inconsistent {key} balance')
        peak = max(abs(row['balance_'+key]) for row in rows)
        budget = status['budgets'][key]
        check((rows[0][key], rows[-1]['inflow_'+key], rows[-1]['balance_'+key], peak)
              == (budget['initial'], budget['inflow'], budget['balance'], budget['max_abs_balance']),
              f'{folder}: {key} history disagrees with status')
        residual = max(residual, peak/scale)
        analytic = max(analytic, max(abs(row[key]-initial-row['time']*rate) for row in rows)/scale)
    return residual, analytic, [row['time'] for row in rows]


def profiles(folder, status, axis, times, contact):
    """Test each saved 3D field and retain plane means in the local frame."""
    shape = status['shape']
    stride = math.prod(shape[:axis])
    planes = [[] for i in range(N)]
    for i in range(status['cells']):
        planes[(i//stride) % N].append(i)
    uniform = {'v': V, 'w': W}
    if contact:
        uniform.update(p=1e5, u=250)
    check(status['frames'] == 3, f'{folder}: expected three frames')
    fields = FIELDS['compressible']
    result = []
    spread = 0.
    drift = dict.fromkeys(uniform, 0.)
    for index in range(3):
        raw, t, step = frame_info(folder, status, index, fields)
        check(step < len(times) and t == times[step] == index*END/2, f'{raw}: wrong frame time')
        data = {}
        with raw.open('rb') as stream:
            for key in fields:
                a = array('f')
                a.fromfile(stream, status['cells'])
                if sys.byteorder != 'little':
                    a.byteswap()
                check(all(map(math.isfinite, a)), f'{raw}: nonfinite {key}')
                data[key] = a
        check(min(data['active']) == max(data['active']) == 1, f'{raw}: inactive cell')
        check(all(abs(a+b-1) <= 1e-6 for a, b in zip(data['alpha1'], data['alpha2'])),
              f'{raw}: inconsistent fractions')
        data['u'], data['v'], data['w'] = rotate([data[k] for k in 'uvw'], -axis)
        frame = {}
        for key, a in data.items():
            scale = max(1., abs(min(a)), abs(max(a)))
            if key in uniform:
                target = uniform[key]
                drift[key] = max(drift[key], max(abs(v-target) for v in a) / abs(target))
            means = []
            for plane in planes:
                values = [a[i] for i in plane]
                spread = max(spread, (max(values)-min(values))/scale)
                means.append(math.fsum(values) / len(values))
            frame[key] = means
        result.append(frame)
    return result, spread, drift


def difference(frames, reference):
    def error(a, b):
        return max(abs(x-y) for x, y in zip(a, b)) / max(1., max(map(abs, b)))
    return max(error(f[k], r[k]) for f, r in zip(frames, reference) for k in f)


def crossing(values, threshold):
    for i in reversed(range(N-1)):
        a, b = values[i:i+2]
        if a >= threshold > b:
            return (i + .5 + (a-threshold)/(a-b))*H
    raise ValueError(f'missing descending crossing at {threshold}')


def errors(final, case):
    exact = oracle.Solution(case)
    ref = [case.recover(*exact.average(i*H, (i+1)*H, END)) for i in range(N)]
    def l1(key):
        values = [getattr(w, key) for w in ref]
        return math.fsum(abs(a-b) for a, b in zip(final[key], values)) / math.fsum(map(abs, values))
    positions = exact.summary(END)['x_m']
    contact = crossing(final['alpha1'], .5)
    row = dict(L1_p=l1('p'), L1_rho=l1('rho'), L1_u=l1('u'),
               MAE_alpha=math.fsum(abs(a-w.alpha) for a, w in zip(final['alpha1'], ref))/N,
               contact_m=contact, contact_error_cells=abs(contact-positions['contact'])/H,
               shock_m='', shock_error_cells='')
    if 'right_shock' in positions:
        shock = crossing(final['p'], .5*(exact.p + case.right.p))
        row.update(shock_m=shock, shock_error_cells=abs(shock-positions['right_shock'])/H)
    return row


def assess(folder, spec, axis, shape, name, device, saved):
    s = checked_run(folder, spec, device=device, level='coarse', blocks=8, shape=shape, spacing=H)
    case = oracle.Case(oracle.EOS(5/3), oracle.AIR, *CASES[name], 1., X0, END, N)
    for f, eos in zip(s['fluids'], (case.eos1, case.eos2)):
        check(math.isclose(f['gamma'], eos.gamma, rel_tol=1e-12) and f['p_inf'] == eos.pi,
              f'{folder}: EOS disagrees with exact solution')
    balance, analytic, times = budgets(folder, s, case, axis)
    frames, spread, drift = profiles(folder, s, axis, times, name == 'contact')
    saved[device, axis] = frames
    gpu = device == 'gpu'
    row = dict(case=name, axis='xyz'[axis], device=device, precision=s['precision'],
               cells=s['cells'], blocks=s['blocks'], time_s=s['time'], steps=s['steps'],
               retries=s['retries'], repair_patches=s['repair_patches'], first_order_steps=s['first_order_steps'],
               peak_cfl=s['peak_cfl'], min_p_Pa=s['min_pressure'], min_c2=s['min_sound_speed_sq'],
               min_partial_density=min(s['min_m1'], s['min_m2']), alpha_min=s['alpha_min'], alpha_max=s['alpha_max'],
               **errors(frames[-1], case), Linf_contact_p=drift.get('p', ''), Linf_contact_u=drift.get('u', ''),
               uniform=max(drift.values()), transverse=spread,
               permutation=difference(frames, saved[device, 0]),
               vs_cpu=difference(frames, saved['cpu', axis]) if gpu else '',
               balance=balance, analytic_totals=analytic)
    tol = 1e-4 if gpu else 1e-6
    limits = dict(L1_p=.02, L1_rho=.02, L1_u=.05, MAE_alpha=.015, contact_error_cells=1.5,
                  shock_error_cells=1.5, uniform=tol, transverse=tol, permutation=2*tol,
                  vs_cpu=5e-4, balance=1e-4 if gpu else 1e-9, analytic_totals=1e-4 if gpu else 1e-5)
    failed = [k for k, limit in limits.items() if row[k] != '' and not row[k] < limit]
    if not (0 <= s['alpha_min'] <= s['alpha_max'] <= 1 and row['min_partial_density'] >= 0
            and s['min_pressure'] > 0 and s['min_sound_speed_sq'] > 0):
        failed.append('admissibility')
    if not (0 < s['peak_cfl'] <= .400001) or s['repair_patches'] or s['first_order_steps']:
        failed.append('time stepping')
    row['passed'] = not failed
    print(f"{folder.name}  {s['steps']} steps  {s['wall_seconds']:.3f} s  "
          + ('failed ' + ', '.join(failed) if failed else 'pass'), flush=True)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--metal', action='store_true', help='also run and compare Metal single')
    parser.add_argument('--summary-only', action='store_true', help='rescore saved runs without solving')
    args = parser.parse_args()
    base = args.out.resolve()
    if not args.summary_only:
        base.mkdir(parents=True, exist_ok=False)
    rows = []
    for name in CASES:
        saved = {}
        for axis in range(3):
            shape = rotate((N, NY, NZ), axis)
            spec = specification(name, axis)
            grid = base/'grids'/spec['grid']
            src = base/(spec['name'] + '.json')
            if not args.summary_only:
                if not grid.exists():
                    make_grid(base, grid, shape, axis)
                src.write_text(json.dumps(spec, indent=2) + '\n')
            for device in (('cpu', 'gpu') if args.metal else ('cpu',)):
                folder = base/f"{name}_{'xyz'[axis]}_{device}"
                if not args.summary_only:
                    with (base/(folder.name + '.log')).open('w') as log:
                        subprocess.run([*SOLAR, '--case', src, '--grid', grid/'coarse',
                                        '--out', folder, '--device', device], stdout=log, check=True)
                rows.append(assess(folder, spec, axis, shape, name, device, saved))
    with (base/'shock_3d.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(v, '.11g') if isinstance(v, float) else v for k, v in row.items()})
    return int(any(not row['passed'] for row in rows))


if __name__ == '__main__':
    sys.exit(main())
