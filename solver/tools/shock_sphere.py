#!/usr/bin/env python3
"""Compare the Mach 1.25 shock/helium sphere with Haas & Sturtevant, Table 2."""
import argparse
from array import array
from bisect import bisect_right
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

if __package__:
    from . import shock_tracker as tracker
    from .memory import read_grid
    from .provenance import ROOT, SOLAR, checked_run
    from .snapshots import FIELDS, check, frame_info
else:
    import shock_tracker as tracker
    from memory import read_grid
    from provenance import ROOT, SOLAR, checked_run
    from snapshots import FIELDS, check, frame_info

CASE = ROOT/'cases/shock_sphere.json'
REF = ROOT/'data/shock_sphere.csv'
SIZE, XMIN = (.24, .0445, .0445), -.105
R, CORE, P0, P2 = .0225, .94904, 101325., 167819.53125
A0, RHO0, NOMINAL = 344., 1.4*P0/344**2, .015/430
SHAPES = {'coarse': (160, 30, 30), 'medium': (224, 42, 42), 'fine': (320, 60, 60)}
REFINED = dict(SHAPES, extra=(480, 90, 90))
SHORT = {'coarse': (120, 30, 30), 'medium': (168, 42, 42), 'fine': (240, 60, 60)}
SIDES = ('OUTFLOW', 'OPEN', 'SYMMETRY', 'SLIP_WALL', 'SYMMETRY', 'SLIP_WALL')
CONSERVED = ('mass1', 'mass2', 'momentum_x', 'momentum_y', 'momentum_z', 'energy')
MISSING = (None,)*3


def design(metal):
    yield 'coarse', 'coarse', 'cpu'
    if metal:
        yield 'metal', 'coarse', 'gpu'
    for grid in ('medium', 'fine'):
        yield grid, grid, 'gpu' if metal else 'cpu'


def extent(shape):
    if tuple(shape) in SHORT.values():
        return (.18,*SIZE[1:])
    check(tuple(shape) in REFINED.values(), 'unexpected shock-tube resolution')
    return SIZE


def archived_design(base):
    shape = json.loads((base/'coarse/status.json').read_text())['shape']
    return SHORT if extent(shape)[0] == .18 else SHAPES


def flags(shape):
    args = ['--origin', str(XMIN), '0', '0', '--size', *map(str, extent(shape)),
            '--cells', *map(str, shape), '--blocks', '2', '2', '2', '--any-count']
    for i, kind in enumerate(SIDES):
        args += ['--side', 'xyz'[i//2] + ('min', 'max')[i%2] + '=' + kind]
    return args


def compute(base, tag, level, device, shapes=SHAPES, case=CASE, reuse_grid=False):
    grids = base/'grids'/level
    grid = grids/'shock_sphere/coarse'
    with (base/(tag + '.log')).open('w') as log:
        if tag != 'metal' and not reuse_grid:
            subprocess.run([ROOT/'mesh/bin/box', 'shock_sphere', 'coarse', grids,
                            *flags(shapes[level])], stdout=log, check=True)
            subprocess.run([ROOT/'mesh/bin/check', grid], stdout=log, check=True)
        subprocess.run([*SOLAR, '--case', case, '--grid', grid, '--out', base/tag,
                        '--device', device], stdout=log, check=True)


def verify_grid(grid, shape, axes):
    meta = json.loads((grid/'grid.json').read_text())
    check(meta['command'].split() == ['box', 'shock_sphere', 'coarse', *flags(shape)],
          f'{grid}: different mesh recipe')
    lines = {}
    dims, blocks, count = read_grid(grid, lines=lines)
    check(dims == shape and blocks == [tuple(n//2 for n in shape)]*8 and count == 24
          and all(axes[k] == lines[k] for k in 'xyz'), f'{grid}: wrong block layout or coordinates')
    # Neutral map uses faces 3/4, 5/6 and 1/2 for x, y and z. Blocks run x first.
    nodes = [n//2+1 for n in shape]
    names = ('left', 'right', 'front', 'back', 'bottom', 'top')
    def face(b, d, high):
        return f'{b+1} {1+2*((d+1)%3)+high} 1 {nodes[(d+1)%3]} 1 {nodes[(d+2)%3]}'
    header, patches, joins = ['8'], [], []
    for b in range(8):
        header.append(' '.join(map(str, (b+1, *nodes))))
        for d in range(3):
            high = (b >> d) & 1
            j = 2*d + high
            patches.append((names[j], SIDES[j] + ' ' + face(b, d, high)))
            if not high:
                joins.append(f'ONE_TO_ONE {face(b,d,1)} {face(b+(1<<d),d,0)} FALSE')
    rows = [' '.join(s.partition('#')[0].split()) for s in (grid/'grid.nmf').read_text().splitlines()]
    rows = [s for s in rows if s]
    sides = [s for s in rows[9:] if not s.startswith('ONE_TO_ONE ')]
    check(rows[:9] == header and len(sides) == count
          and sorted(zip(meta['names'], sides)) == sorted(patches)
          and sorted(s for s in rows[9:] if s.startswith('ONE_TO_ONE ')) == sorted(joins),
          f'{grid}: unexpected grid.nmf boundary or join')


def rise(x, p, incident=False, p2=P2):
    """Find the leading compression, never substituting a larger later jump."""
    # An incident probe row has a finite aperture and a known plateau.
    # The refracted/transmitted wave has a changing local peak.
    if incident:
        first, end, jump = 1, len(p)-1, p2-P0
    else:
        gate = .002*P0
        first = next((i for i in range(1, len(p)-1) if min(p[i], p[i+1]) > P0+gate), None)
        if first is None or abs(p[0]-P0) >= gate:
            return MISSING
        end = first
        while end < min(len(p)-1, first+5) and p[end+1] > p[end]:
            end += 1
        jump = p[end]-P0
        if jump < .01*P0:
            return MISSING
    result = []
    for f in tracker.LEVELS:
        q = P0+f*jump
        j = next((i for i in range(first, end+1) if p[i] >= q), None)
        if j is None or p[j-1] >= q:
            return MISSING
        result.append(tracker.crossing(x, p, j, q))
    return tuple(result)


def impact_time(incident):
    before = [(t, q[1]) for t, q, *_ in incident if t <= 28e-6+tracker.EPS]
    check(len(before) >= 8 and before[0][0] == 0 and before[-1][0] >= 24e-6
          and all(x is not None and x >= R+.002 for t, x in before)
          and all(0 < b[0]-a[0] <= tracker.MAX_DT+tracker.EPS for a, b in zip(before, before[1:])),
          'cannot establish pre-impact trajectory')
    speed, offset, residual = tracker.line(before)
    check(speed < 0, 'incident shock must travel left')
    return (R-offset)/speed, -speed, residual


def tracks(x, samples, core=CORE):
    rows = []
    for t, p, a in samples:
        check(math.isfinite(t) and (not rows or t > rows[-1][0]) and len(p) == len(a) == len(x)
              and all(math.isfinite(v) and v > 0 for v in p) and all(0 <= v <= 1 for v in a),
              'invalid centerline time, pressure or fraction')
        left, right = zip(*(tracker.interfaces(x, a, f*core) for f in tracker.LEVELS))
        rows.append((t, rise(x, p), left, right))
    return rows


def positioned(row, feature):
    """A resolved pressure rise in the wrong gas is a missing measurement."""
    t, q, left, right = row
    if feature in ('refracted', 'transmitted'):
        if None in q or left[1] is None:
            q = MISSING
        elif feature == 'refracted' and not (left[1] < q[1] < right[1]):
            q = MISSING
        elif feature == 'transmitted' and not q[1] < left[1]:
            q = MISSING
    return t, q, left, right


def planar_impact(spec=None):
    """Instantaneous normal interaction at the pole. No curved geometry or soap film."""
    sys.path.insert(0,str(ROOT/'solver/tests'))
    try:
        from riemann_reference import Case, EOS, Solution, State
    finally:
        sys.path.pop(0)
    regions=(spec or json.loads(CASE.read_text()))['initial']['regions']
    def state(region):
        w=region['state']
        return State(w['m1'],w['m2'],w['velocity'][0],w['pressure'],w['alpha1'])
    initial=Case(EOS(5/3),EOS(1.4),state(regions[0]),state(regions[1]),1.,.5,1e-5,256)
    exact=Solution(initial)
    return dict(planar_contact_m_s=-exact.u,planar_refracted_m_s=-exact.left.outer,
                planar_star_pressure_Pa=exact.p)


def acceleration(impact, axial):
    """Exploratory time-window diagnostics. They never change the primary score."""
    diagnostic={}
    for a,b in [(0,20),(0,40),(40,70),(70,100)]:
        points=[(t-impact,x[1]) for t,_,_,x in axial
                if a*1e-6-tracker.EPS <= t-impact <= b*1e-6+tracker.EPS]
        ok=(len(points)>=8 and points[0][0]-a*1e-6<=tracker.MAX_DT+tracker.EPS
            and b*1e-6-points[-1][0]<=tracker.MAX_DT+tracker.EPS
            and all(x is not None for _,x in points)
            and all(v[0]-u[0]<=tracker.MAX_DT+tracker.EPS for u,v in zip(points,points[1:])))
        diagnostic[f'upstream_{a}_{b}_m_s']=-tracker.line(points)[0] if ok else ''
    # Haas (1984), Fig. 13.1. Interpolate the calculation at the listed exposure
    # delays. This cannot recover measured positions or the authors' fit endpoints.
    times = [r[0]-impact for r in axial]
    observed = []
    for delay in (10, 20, 30, 42, 50, 61, 82):
        t = delay*1e-6
        k = bisect_right(times, t)
        if not 0 < k < len(times):
            break
        a, b = times[k-1:k+1]
        u, v = (r[3][1] for r in axial[k-1:k+1])
        if u is None or v is None or not 0 < b-a <= tracker.MAX_DT+tracker.EPS:
            break
        observed.append((t, u+(v-u)*(t-a)/(b-a)))
    diagnostic['upstream_photo_delays_m_s'] = -tracker.line(observed)[0] if len(observed) == 7 else ''
    return diagnostic


def fits(incident, axial, spec=None):
    impact, incoming, residual = impact_time(incident)
    nominal = NOMINAL
    if spec:
        shocked = spec['initial']['regions'][1]['state']
        speed = -shocked['velocity'][0]/(1-RHO0/shocked['m2'])
        nominal = .015/speed
    with REF.open() as stream:
        refs = list(csv.DictReader(r for r in stream if not r.startswith('#')))
    check([r['feature'] for r in refs] == ['incident', 'refracted', 'upstream', 'transmitted'],
          'unexpected sphere reference')
    results = []
    for ref in refs:
        name = ref['feature']
        rows = incident if name == 'incident' else [positioned(r, name) for r in axial]
        fit = tracker.score(rows, impact, ref)
        start, end = (float(ref[k]) for k in ('start_us', 'end_us'))
        v = fit.get('level_speeds_m_s', ('', '', ''))
        times = fit.get('measured_us', ('', ''))
        results.append(dict(feature=name, target_m_s=fit['target_m_s'], tolerance_m_s=fit['tolerance_m_s'],
                            start_us=start, end_us=end, first_us=times[0], last_us=times[1],
                            samples=fit['samples'], level25_m_s=v[0], speed_m_s=v[1], level75_m_s=v[2],
                            secant_m_s=fit.get('secant_m_s', ''), residual_m=fit.get('max_residual_m', ''),
                            change_m_s='', issues=' / '.join(fit['issues'])))
    return dict(impact_us=impact*1e6, impact_shift_us=(impact-nominal)*1e6, **acceleration(impact,axial),
                **planar_impact(spec),
                incoming_m_s=incoming, incoming_residual_m=residual), results


def read_series(path):
    with path.open() as stream:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    check(rows and all(math.isfinite(v) for row in rows for v in row.values()), f'{path}: invalid data')
    return rows


def account(rows, s, spec):
    check(rows[0]['time'] == 0 and rows[0]['step'] == 0
          and rows[-1]['step'] == s['steps'] and rows[-1]['time'] == s['time']
          and all(a['time'] < b['time'] and a['step'] < b['step'] for a, b in zip(rows, rows[1:])),
          'incomplete or disordered history')
    check(all(rows[-1][k] == s[k] for k in ('retries', 'repair_patches', 'first_order_steps')),
          'history counts disagree with status')
    for r in rows:
        check(s['alpha_min'] <= r['alpha_min'] <= r['alpha_max'] <= s['alpha_max']
              and all(r[k] >= s[k] for k in ('min_m1', 'min_m2', 'min_pressure', 'min_sound_speed_sq'))
              and 0 <= r['cfl'] <= s['peak_cfl'], 'history extrema disagree with status')
    diagnostics = {}
    for name in CONSERVED:
        initial = rows[0][name]
        net, err = 'inflow_'+name, 'balance_'+name
        peak = max(abs(r[err]) for r in rows)
        check(rows[0][net] == 0 and all(r[name]-initial-r[net] == r[err] for r in rows),
              f'inconsistent {name} balance')
        b = s['budgets'][name]
        check((initial, rows[-1][net], rows[-1][err], peak)
              == (b['initial'], b['inflow'], b['balance'], b['max_abs_balance']),
              f'{name} history disagrees with status')
        # Transverse momentum of a quarter tube includes the symmetry-plane forces.
        scale = RHO0*math.prod(extent(s['shape']))*A0 if name in ('momentum_y', 'momentum_z') else abs(initial)
        check(scale > 0, f'zero reference for {name}')
        diagnostics['rel_'+name] = peak/scale
    helium = spec['initial']['regions'][0]['state']['m1']*math.pi*R**3/3
    diagnostics['initial_mass1_error'] = abs(rows[0]['mass1']/helium-1)
    diagnostics['mass1_drift'] = max(abs(r['mass1']/rows[0]['mass1']-1) for r in rows)
    return diagnostics


def incident_rows(folder, probes, faces, history, p2=P2):
    rows = read_series(folder/'probes.csv')
    check(len(rows) == len(history)*len(probes), 'incomplete probe schedule')
    indices = [bisect_right(faces, p[0])-1 for p in probes]
    x = [(faces[i]+faces[i+1])/2 for i in indices]
    check(all(a < b for a, b in zip(x, x[1:])), 'duplicate incident probe cells')
    result = []
    for i, h in enumerate(history):
        group = rows[i*len(x):(i+1)*len(x)]
        for j, r in enumerate(group):
            check(r['time'] == h['time'] and r['step'] == h['step'] and r['probe'] == j
                  and [r[k] for k in 'xyz'] == probes[j] and 0 <= r['alpha1'] <= 1
                  and r['p'] > 0 and min(r['m1'], r['m2']) >= 0 and r['m1']+r['m2'] > 0,
                  'invalid probe record')
        result.append((h['time'], rise(x, [r['p'] for r in group], incident=True, p2=p2), MISSING, MISSING))
    return result


def symmetry(data, shape):
    """Largest scaled volume mean absolute difference under y,z exchange."""
    nx, ny, nz = shape
    check(ny == nz, 'symmetry requires equal transverse sizes')
    scales = dict(alpha1=1., alpha2=1., u=A0, v=A0, p=P0, m1=RHO0, m2=RHO0, E=P0, rho=RHO0)
    peak = 0.
    for field, scale in scales.items():
        a, b = data[field], data['w' if field == 'v' else field]
        total = 0.
        # Opposite off-diagonal pairs are identical except for the velocity exchange.
        for k in range(nz):
            for j in range(ny if field == 'v' else k):
                m, n = nx*(k*ny+j), nx*(j*nz+k)
                total += sum(abs(u-v) for u, v in zip(a[m:m+nx], b[n:n+nx]))
        factor = 1 if field == 'v' else 2
        peak = max(peak, factor*total/(scale*len(a)))
    return peak


def field_checks(data, shape, shocked=None):
    nx, ny, nz = shape
    check(min(data['active']) == max(data['active']) == 1
          and min(min(data[k]) for k in ('rho', 'p', 'E')) > 0
          and min(min(data[k]) for k in ('m1', 'm2', 'alpha1', 'alpha2')) >= 0
          and all(a <= 1 and b <= 1 and abs(a+b-1) < 1e-6 for a,b in zip(data['alpha1'], data['alpha2']))
          and all(abs(m+n-r) < 1e-6*r for m,n,r in zip(data['m1'], data['m2'], data['rho'])),
          'inadmissible or inconsistent full field')
    # Material must be absent at both ends. Compare with the undisturbed air states.
    drift = 0.
    if shocked is None:
        shocked = json.loads(CASE.read_text())['initial']['regions'][1]['state']
    for key, a, b, scale in (('p', P0, shocked['pressure'], P0), ('alpha1', 0, 0, 1),
                             ('u', 0, shocked['velocity'][0], A0), ('v', 0, 0, A0),
                             ('w', 0, 0, A0), ('rho', RHO0, shocked['m2'], RHO0)):
        drift = max(drift, max(abs(v-a) for v in data[key][::nx])/scale,
                    max(abs(v-b) for v in data[key][nx-1::nx])/scale)
    return drift, symmetry(data, shape)


def snapshots(folder, s, out, history, samples, shocked=None):
    fields = FIELDS['compressible']
    check(s['frames'] == 7, 'incomplete snapshot schedule')
    step_times = {r['step']: r['time'] for r in history}
    expected = set(range(0, s['steps']+1, out['history_every']))
    drift = sym = 0.
    for i in range(s['frames']):
        raw, t, step = frame_info(folder, s, i, fields)
        row_t, p, a = samples[i*15]
        check(abs(t-i*out['every']) < 1e-15 and step_times.get(step) == t
              and abs(t-row_t) < 1e-15, f'{raw}: inconsistent time')
        expected.add(step)
        data = {}
        with raw.open('rb') as stream:
            for key in fields:
                v = array('f')
                v.fromfile(stream, s['cells'])
                if sys.byteorder != 'little':
                    v.byteswap()
                check(all(map(math.isfinite, v)), f'{raw}: nonfinite {key}')
                data[key] = v
        check(data['p'][:len(p)] == array('f', p) and data['alpha1'][:len(a)] == array('f', a),
              f'{raw}: centerline disagrees with full field')
        end, diff = field_checks(data, s['shape'], shocked)
        drift, sym = max(drift, end), max(sym, diff)
    check(set(step_times) == expected, 'missing or extra history samples')
    return dict(end_drift=drift, symmetry=sym), {k: data[k] for k in ('alpha1', 'p')}


def assess(base, tag, level, device, spec=None, shapes=None):
    folder = base/tag
    spec = spec or json.loads(CASE.read_text())
    core, shocked = (r['state'] for r in spec['initial']['regions'])
    p2 = shocked['pressure']
    shape, out = (shapes or archived_design(base))[level], spec['output']
    h = tuple(d/n for d, n in zip(extent(shape), shape))
    s = checked_run(folder, spec, device=device, level='coarse', blocks=8,
                    shape=shape, spacing=h, x0=XMIN)
    check(s['centerline_jk'] == [0, 0] and s['centerline_every'] == out['centerline_every'],
          'wrong centerline schedule or indices')
    check(all(math.isclose(f['gamma'], g, rel_tol=1e-12) and f['p_inf'] == 0
              for f,g in zip(s['fluids'], (5/3, 1.4))), 'unexpected gas EOS')
    axes = json.loads((folder/'axes.json').read_text())
    verify_grid(base/'grids'/level/'shock_sphere/coarse', shape, axes)
    history = read_series(folder/'history.csv')
    budgets = account(history, s, spec)
    incident = incident_rows(folder, out['probes'], axes['x'], history, p2)
    with (folder/'centerline.csv').open() as stream:
        samples = list(tracker.centerline(stream, shape[0]))
    check(len(samples) == 91 and all(abs(r[0]-i*out['centerline_every']) < 1e-15
                                      for i, r in enumerate(samples)), 'wrong centerline times')
    x = [(a+b)/2 for a,b in zip(axes['x'], axes['x'][1:])]
    impact, results = fits(incident, tracks(x, samples, core['alpha1']), spec)
    metrics, final = snapshots(folder, s, out, history, samples, shocked)
    metrics['end_drift'] = max(metrics['end_drift'],
                               max(max(abs(p[0]-P0), abs(p[-1]-p2))/P0 for _,p,_ in samples))
    info = dict(series=tag, device=device, precision=s['precision'], cells=s['cells'], blocks=s['blocks'],
                nx=shape[0], ny=shape[1], nz=shape[2], steps=s['steps'], retries=s['retries'],
                repair_patches=s['repair_patches'], first_order_steps=s['first_order_steps'],
                peak_cfl=s['peak_cfl'], min_pressure=s['min_pressure'], min_sound_speed_sq=s['min_sound_speed_sq'],
                alpha_min=s['alpha_min'], alpha_max=s['alpha_max'], min_m1=s['min_m1'], min_m2=s['min_m2'],
                **impact, **budgets, **metrics, parity_p='', parity_alpha1='', parity_speed='')
    return info, [dict(series=tag, **fit) for fit in results], final


def compare(info, rows, final, previous, cpu):
    if previous:
        for a, b in zip(rows, previous):
            if a['speed_m_s'] != '' and b['speed_m_s'] != '':
                a['change_m_s'] = a['speed_m_s']-b['speed_m_s']
    if info['series'] == 'metal':
        for key, a in final.items():
            b = cpu[key]
            info['parity_'+key] = math.fsum(abs(x-y) for x,y in zip(a,b))/math.fsum(map(abs,b))
        if all(r['change_m_s'] != '' for r in rows):
            info['parity_speed'] = max(abs(r['change_m_s'])/r['target_m_s'] for r in rows)


def failures(r):
    gpu = r['device'] == 'gpu'
    budget = 1e-4 if gpu else 1e-9
    limits = {'rel_'+key: budget for key in CONSERVED}
    limits.update(mass1_drift=budget, initial_mass1_error=1e-5, symmetry=1e-4 if gpu else 1e-7,
                  end_drift=1e-3, incoming_residual_m=.0015, impact_shift_us=4.)
    if r['series'] == 'metal':
        limits.update(parity_p=.02, parity_alpha1=.02, parity_speed=.02)
    issues = [key for key, value in limits.items() if r[key] == '' or not abs(r[key]) <= value]
    if not (r['min_pressure'] > 0 and r['min_sound_speed_sq'] > 0
            and min(r['min_m1'], r['min_m2']) >= 0 and 0 <= r['alpha_min'] <= r['alpha_max'] <= 1):
        issues.append('admissibility')
    if not 0 < r['peak_cfl'] <= .400001 or r['repair_patches'] or r['first_order_steps']:
        issues.append('time stepping')
    return issues


def write(path, rows):
    with path.open('x', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(v, '.11g') if isinstance(v, float) else v for k, v in row.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out', type=Path, help='run in a new directory')
    mode.add_argument('--read', type=Path, help='rescore an archived batch without solving')
    parser.add_argument('--results', type=Path, help='new CSV directory for --read')
    parser.add_argument('--metal', action='store_true', help='repeat coarse on Metal and use Metal for refinement')
    parser.add_argument('--short', action='store_true', help='reproduce the original 180 mm tube-end sensitivity check')
    args = parser.parse_args()
    if bool(args.read) != bool(args.results):
        parser.error('use --read with --results, or --out by itself')
    if args.read and args.short:
        parser.error('--read detects the tube length from the archived run')
    base = (args.out or args.read).resolve()
    target = args.results.resolve() if args.results else base
    if target.exists():
        parser.error(f'{target} exists, choose a new directory')
    if args.out:
        base.mkdir(parents=True)
    metal = args.metal or (base/'metal').is_dir()
    shapes = archived_design(base) if args.read else (SHORT if args.short else SHAPES)
    info, rows = [], []
    previous = cpu = None
    for tag, level, device in design(metal):
        print(tag, shapes[level], device, flush=True)
        if args.out:
            compute(base, tag, level, device, shapes)
        run, speeds, final = assess(base, tag, level, device)
        compare(run, speeds, final, previous, cpu)
        if tag == 'coarse':
            cpu = final
        previous = speeds
        run['issues'] = ' / '.join(failures(run))
        run['passed'] = not run['issues'] and not any(r['issues'] for r in speeds)
        print('  numerical checks', run['issues'] or 'pass', flush=True)
        for r in speeds:
            print(' ', r['feature'], r['speed_m_s'], r['issues'] or 'pass', flush=True)
        info.append(run)
        rows.extend(speeds)
    if args.read:
        target.mkdir(parents=True)
    write(target/'shock_sphere.csv', rows)
    write(target/'shock_sphere_runs.csv', info)
    print('Results', target)
    return int(any(not r['passed'] for r in info))


if __name__ == '__main__':
    sys.exit(main())
