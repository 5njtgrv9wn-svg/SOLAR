#!/usr/bin/env python3
"""Verify the four helium-sphere pole states against planar Riemann solutions."""
import argparse
from array import array
import json
import math
from pathlib import Path
import subprocess
import sys

if __package__:
    from .shock_sphere_sensitivity import MATRIX, experiment
    from .shock_sphere import read_series, write
    from .shock_tracker import crossing, line
    from .memory import read_grid
    from .provenance import ROOT, SOLAR, checked_run
    from .snapshots import FIELDS, check, frame_info
else:
    from shock_sphere_sensitivity import MATRIX, experiment
    from shock_sphere import read_series, write
    from shock_tracker import crossing, line
    from memory import read_grid
    from provenance import ROOT, SOLAR, checked_run
    from snapshots import FIELDS, check, frame_info

sys.path.insert(0, str(ROOT/'solver/tests'))
try:
    from riemann_reference import Case, EOS, Solution, State
finally:
    sys.path.pop(0)

LENGTH, POLE, END = .12, .09, 60e-6
SIZES = (160, 320, 640)
PROFILES = dict(L1_p=.005, L1_rho=.015, L1_u=.02, MAE_alpha=.008)


def problem(speed, pure, n):
    source = experiment(speed, pure)
    fill, air = (r['state'] for r in source['initial']['regions'])
    split = dict(type='halfspace', point=[POLE, 0, 0], normal=[1, 0, 0])
    tag = ('pure' if pure else 'mix') + f'{speed}_{n}'
    spec = dict(name=tag, mode='compressible', grid='tube', fluids=source['fluids'],
                order=source['order'], cfl=source['cfl'], t_end=END,
                output=dict(every=END/6, history_every=1),
                initial=dict(background=air, regions=[dict(shape=split, state=fill)]))

    def state(w):
        return State(w['m1'], w['m2'], w['velocity'][0], w['pressure'], w['alpha1'])
    exact = Solution(Case(EOS(5/3), EOS(1.4), state(fill), state(air), LENGTH, POLE, END, n))
    check(exact.left.kind == 'shock' and exact.right.kind == 'fan'
          and 0 < POLE + END*exact.left.outer < POLE < POLE + END*exact.right.outer < LENGTH,
          'expected a left-going shock and a right-going fan inside the tube')
    return spec, exact


def flags(n):
    return ['--size', str(LENGTH), str(LENGTH/n), '--cells', str(n), '1',
            '--blocks', '2', '1', '--any-count', '--side', 'xmin=OUTFLOW', '--side', 'xmax=OPEN']


def verify_grid(grid, n):
    meta = json.loads((grid/'grid.json').read_text())
    axes = {}
    shape, blocks, count = read_grid(grid, lines=axes)
    check(meta['geometry'] == 'tube' and meta['level'] == 'coarse' and meta['kind'] == 'uniform'
          and meta['command'].split() == ['box', 'tube', 'coarse', *flags(n)]
          and shape == (n, 1, 1) and blocks == [(n//2, 1, 1)]*2 and count == 10,
          f'{grid}: unexpected mesh recipe or dimensions')
    nodes = n//2 + 1
    rows = [' '.join(s.partition('#')[0].split()) for s in (grid/'grid.nmf').read_text().splitlines()]
    expected = ['2', f'1 {nodes} 2 2', f'2 {nodes} 2 2']
    for b, end in [(1, 'OUTFLOW 1 3'), (2, 'OPEN 2 4')]:
        expected.append(end+' 1 2 1 2')
        expected.extend(f'Symmetry-Y {b} {f} 1 2 1 {nodes}' for f in (5, 6))
        expected.extend(f'WALL {b} {f} 1 {nodes} 1 2' for f in (1, 2))
    expected.append('ONE_TO_ONE 1 4 1 2 1 2 2 3 1 2 1 2 FALSE')
    check([s for s in rows if s] == expected, f'{grid}: unexpected boundary or join')
    return axes


def balances(history, status, case):
    """Check history bookkeeping and the independent constant far-field fluxes."""
    counts = ('retries', 'repair_patches', 'first_order_steps')
    check(len(history) == status['steps']+1 and history[-1]['time'] == END
          and history[0]['time'] == 0 and all(history[-1][k] == status[k] for k in counts)
          and max(r['cfl'] for r in history) == status['peak_cfl'], 'incomplete history')
    prev = 0.
    for i, r in enumerate(history):
        check(r['step'] == i and (i == 0 or r['time'] > prev)
              and abs(r['time']-prev-r['dt']) <= 1e-13*END and 0 <= r['cfl'] <= status['peak_cfl']
              and status['alpha_min'] <= r['alpha_min'] <= r['alpha_max'] <= status['alpha_max']
              and all(r[k] >= status[k] for k in ('min_m1', 'min_m2', 'min_pressure', 'min_sound_speed_sq')),
              f'inconsistent history at step {i}')
        prev = r['time']
    area = (case.length/case.cells)**2
    left, right = case.left, case.right
    residual = analytic = 0.
    fields = ('mass1', 'mass2', 'momentum_x', 'energy')
    for name, a, b, f, g in zip(fields, case.conserved(left), case.conserved(right),
                               case.flux(left), case.flux(right)):
        initial = area*(case.x0*a + (case.length-case.x0)*b)
        rate = area*(f-g)
        scale = max(abs(initial), abs(rate*END))
        net, err = 'inflow_'+name, 'balance_'+name
        peak = max(abs(r[err]) for r in history)
        check(history[0][net] == 0 and all(r[name]-history[0][name]-r[net] == r[err] for r in history)
              and status['budgets'][name] == dict(initial=history[0][name], inflow=history[-1][net],
                  balance=history[-1][err], max_abs_balance=peak), 'inconsistent '+name+' budget')
        residual = max(residual, peak/scale)
        analytic = max(analytic, max(abs(r[name]-initial-r['time']*rate) for r in history)/scale)
    transverse = max(abs(r[k]) for r in history for k in ('momentum_y', 'momentum_z'))
    return dict(balance=residual, analytic_totals=analytic, transverse=transverse)


def check_totals(q, row, h):
    """Tie each binary32 profile to the corresponding full-precision history."""
    totals = dict(mass1=math.fsum(q['m1']), mass2=math.fsum(q['m2']), energy=math.fsum(q['E']),
                  momentum_x=math.fsum(r*u for r, u in zip(q['rho'], q['u'])))
    check(all(math.isclose(v*h**3, row[k], rel_tol=1e-6) for k, v in totals.items()),
          'snapshot totals disagree with history')


def frames(folder, status, history, case):
    n = case.cells
    check(status['frames'] == 7, f'{folder}: expected seven frames')
    fields = FIELDS['compressible']
    for index in range(7):
        raw, t, step = frame_info(folder, status, index, fields)
        check(step < len(history) and t == history[step]['time'] and abs(t-index*END/6) <= 1e-15,
              f'{raw}: unexpected snapshot time or step')
        q = {}
        with raw.open('rb') as stream:
            for k in fields:
                values = array('f')
                values.fromfile(stream, n)
                if sys.byteorder != 'little':
                    values.byteswap()
                check(all(map(math.isfinite, values)), f'{raw}: nonfinite {k}')
                q[k] = values
        check(min(q['active']) == max(q['active']) == 1
              and min(min(q[k]) for k in ('rho', 'p', 'E')) > 0
              and min(min(q[k]) for k in ('m1', 'm2', 'alpha1', 'alpha2')) >= 0
              and all(a <= 1 and b <= 1 and abs(a+b-1) < 1e-6 for a, b in zip(q['alpha1'], q['alpha2']))
              and all(abs(a+b-rho) < 1e-6*rho for a, b, rho in zip(q['m1'], q['m2'], q['rho'])),
              f'{raw}: invalid saved state')
        check_totals(q, history[step], case.length/n)
        if index == 0:
            for i in range(n):
                w = case.left if (i+.5)*LENGTH/n < POLE else case.right
                expected = dict(alpha1=w.alpha, p=w.p, m1=w.m1, m2=w.m2, u=w.u, v=0, w=0,
                                E=case.conserved(w)[3])
                check(all(math.isclose(q[k][i], val, rel_tol=2e-6) for k, val in expected.items()),
                      f'{raw}: initial data differ at cell {i}')
        else:
            yield t, q


def locate(x, q, exact):
    """Require a single unambiguous crossing of each level in the correct order."""
    def unique(v, level, rising):
        ids = [i for i in range(1, len(x)) if (v[i-1] < level) != (v[i] < level)]
        if len(ids) != 1 or (v[0] < level) != rising:
            return None
        return crossing(x, v, ids[0], level)
    contact = unique(q['alpha1'], exact.case.left.alpha/2, False)
    shock = unique(q['p'], (exact.case.left.p + exact.p)/2, True)
    if None not in (contact, shock) and shock >= contact:
        return None, None
    return contact, shock


def measure(samples, exact):
    case = exact.case
    h = case.length/case.cells
    x = [(i+.5)*h for i in range(case.cells)]
    tracks = [(t, *locate(x, q, exact)) for t, q in samples]
    result = {}
    for j, (name, speed) in enumerate([('contact', -exact.u), ('refracted', -exact.left.outer)], 1):
        points = [(r[0], r[j]) for r in tracks if r[j] is not None]
        measured = error = cells = ''
        if len(points) == 6:
            measured = -line(points)[0]
            error = abs(measured/speed - 1)
            cells = max(abs(y-case.x0+t*speed)/h for t, y in points)
        result.update({name+'_exact_m_s': speed, name+'_m_s': measured,
                       name+'_relative_error': error, name+'_max_error_cells': cells})
    final = samples[-1][1]
    pos = exact.summary(END)['x_m']
    result['star_exact_Pa'] = exact.p
    for label, a, b in [('fill', pos['left_shock'], pos['contact']),
                        ('air', pos['contact'], pos['right_tail'])]:
        p = [p for xi, p in zip(x, final['p']) if a+(b-a)/4 <= xi <= b-(b-a)/4]
        result[label+'_star_Pa'] = math.fsum(p)/len(p)
        result[label+'_star_error'] = math.fsum(abs(v/exact.p-1) for v in p)/len(p)
    ref = [case.recover(*exact.average(i*h, (i+1)*h, END)) for i in range(case.cells)]
    for k in ('p', 'rho', 'u', 'alpha'):
        expected = [getattr(w, k) for w in ref]
        values = final['alpha1' if k == 'alpha' else k]
        error = math.fsum(abs(a-b) for a, b in zip(expected, values))
        if k == 'alpha':
            result['MAE_alpha'] = error/case.cells
        else:
            result['L1_'+k] = error/math.fsum(map(abs, expected))
    return result


def failures(row, coarse):
    gpu = row['device'] == 'gpu'
    limits = dict(contact_max_error_cells=1.5, refracted_max_error_cells=1.5,
                  fill_star_error=.01, air_star_error=.01, transverse=0.,
                  balance=1e-4 if gpu else 1e-9, analytic_totals=1e-4 if gpu else 1e-5)
    fine = row['cells'] == SIZES[-1]
    if fine:
        limits.update(PROFILES, contact_relative_error=.02, refracted_relative_error=.005)
    issues = [k for k, v in limits.items() if row[k] == '' or not 0 <= row[k] <= v]
    if fine:
        issues.extend(k+' refinement' for k in PROFILES if row[k] > .6*coarse[k])
    if not (0 <= row['alpha_min'] <= row['alpha_max'] <= 1 and min(row['min_m1'], row['min_m2']) >= 0
            and row['min_pressure'] > 0 and row['min_sound_speed_sq'] > 0):
        issues.append('admissibility')
    if not 0 < row['peak_cfl'] <= .400001 or row['repair_patches'] or row['first_order_steps']:
        issues.append('time stepping')
    return issues


def assess(folder, spec, exact, device, axes):
    n = exact.case.cells
    s = checked_run(folder, spec, device=device, level='coarse', shape=(n, 1, 1), spacing=LENGTH/n, blocks=2)
    check(all(math.isclose(f['gamma'], g, rel_tol=1e-12) and f['p_inf'] == 0
              for f, g in zip(s['fluids'], (5/3, 1.4))), f'{folder}: EOS disagrees with reference')
    saved = json.loads((folder/'axes.json').read_text())
    check(all(saved[k] == axes[k] for k in 'xyz'), f'{folder}: solver and grid coordinates disagree')
    history = read_series(folder/'history.csv')
    row = {k: s[k] for k in ('device', 'precision', 'cells', 'steps', 'peak_cfl', 'retries',
                              'repair_patches', 'first_order_steps', 'alpha_min', 'alpha_max',
                              'min_m1', 'min_m2', 'min_pressure', 'min_sound_speed_sq')}
    row.update(balances(history, s, exact.case))
    row.update(measure(list(frames(folder, s, history, exact.case)), exact))
    return row


def study(base, devices, solve):
    grids = {}
    for n in SIZES:
        path = base/'grids'/str(n)
        grid = path/'tube/coarse'
        if solve:
            with (base/f'grid_{n}.log').open('x') as log:
                subprocess.run([ROOT/'mesh/bin/box', 'tube', 'coarse', path, *flags(n)], stdout=log, check=True)
                subprocess.run([ROOT/'mesh/bin/check', grid], stdout=log, check=True)
        grids[n] = grid, verify_grid(grid, n)
    rows = []
    for speed, pure in MATRIX:
        coarse = {}
        for n in SIZES:
            spec, exact = problem(speed, pure, n)
            src = base/(spec['name']+'.json')
            if solve:
                with src.open('x') as stream:
                    stream.write(json.dumps(spec, indent=2)+'\n')
            check(json.loads(src.read_text()) == spec, f'{src}: input differs from study')
            grid, axes = grids[n]
            for device in devices:
                folder = base/(spec['name']+'_'+device)
                if solve:
                    with (base/(folder.name+'.log')).open('x') as log:
                        subprocess.run([*SOLAR, '--case', src, '--grid', grid, '--out', folder,
                                        '--device', device], stdout=log, check=True)
                row = dict(incident_m_s=speed, fill='pure' if pure else 'mix')
                row.update(assess(folder, spec, exact, device, axes))
                if n == SIZES[0]:
                    coarse[device] = row
                row['issues'] = ' / '.join(failures(row, coarse[device]))
                row['passed'] = not row['issues']
                print(folder.name, row['issues'] or 'pass', flush=True)
                rows.append(row)
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out', type=Path, help='solve in a new directory')
    mode.add_argument('--read', type=Path, help='rescore an archived series')
    parser.add_argument('--results', type=Path, help='new score directory for --read')
    parser.add_argument('--metal', action='store_true', help='also run the entire matrix on Metal')
    args = parser.parse_args(argv)
    if bool(args.read) != bool(args.results) or (args.read and args.metal):
        parser.error('use --out [--metal] or --read with --results')
    base = (args.out or args.read).resolve()
    target = args.results or args.out
    if target.exists() or target.is_symlink() or (args.read and base in target.resolve().parents):
        parser.error('choose a new directory outside the archived series')
    manifest = base/'devices.json'
    if args.out:
        base.mkdir(parents=True)
        devices = ['cpu', 'gpu'] if args.metal else ['cpu']
        manifest.write_text(json.dumps(devices)+'\n')
    else:
        devices = json.loads(manifest.read_text())
        check(devices in (['cpu'], ['cpu', 'gpu']), 'unexpected device list')
    rows = study(base, devices, bool(args.out))
    if args.read:
        target.mkdir(parents=True)
    write(target/'planar_impact.csv', rows)
    return int(any(not r['passed'] for r in rows))


if __name__ == '__main__':
    raise SystemExit(main())
