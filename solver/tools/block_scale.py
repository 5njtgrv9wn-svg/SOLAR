#!/usr/bin/env python3
"""Check the moving capillary sphere on one and 1,000 assembled input blocks."""
import argparse
from array import array
import json
import math
import os
from pathlib import Path
import re
import struct
import subprocess
import sys
import time

if __package__:
    from . import spatial
    from .provenance import ROOT, SOLAR, full_history
    from .snapshots import FIELDS, check, frame_info, read_json
else:
    import spatial
    from provenance import ROOT, SOLAR, full_history
    from snapshots import FIELDS, check, frame_info, read_json

N, SPLIT, FRAMES = 160, 10, 5
CASE = ROOT/'cases/spatial_cube_capillary.json'
TIMERS = {'darwin': ['/usr/bin/time', '-l'],
          'linux': ['/usr/bin/time', '-f', '%M maximum resident set size KiB']}


def design(metal):
    yield 'cpu', SPLIT
    if metal:
        yield 'gpu', SPLIT
    yield ('gpu' if metal else 'cpu'), 1


def flags(parts):
    args = ['--size', '1', '1', '1', '--cells', *([str(N//4)]*3), '--blocks', *([str(parts)]*3)]
    for side in ('xmin', 'xmax', 'ymin', 'ymax'):
        args.extend(['--side', side+'=SLIP_WALL'])
    return [*args, '--side', 'zmin=PERIODIC']


def topology(parts):
    """Expected neutral-map order for full faces. Blocks run fastest along x."""
    m = N//parts+1
    def face(block, side):
        return f'{block+1} {side} 1 {m} 1 {m}'

    header = [str(parts**3)] + [f'{i+1} {m} {m} {m}' for i in range(parts**3)]
    walls, wraps, joins, names = [], [], [], []
    for i in range(parts**3):
        for d, low in enumerate((3, 5, 1)):
            stride = parts**d
            offset = i//stride % parts
            if offset < parts-1:
                joins.append(f'ONE_TO_ONE {face(i, low+1)} {face(i+stride, low)} FALSE')
            if d == 2:
                if offset == 0:
                    other = i+(parts-1)*stride
                    wraps.append(f'PERIODIC {face(i, low)} {face(other, low+1)} FALSE')
            else:
                for high in (0, 1):
                    if offset == high*(parts-1):
                        walls.append('SLIP_WALL '+face(i, low+high))
                        names.append(('left', 'right', 'front', 'back')[2*d+high])
    return header + walls + wraps + joins, names


def check_points(path, parts):
    """Check every little-endian PLOT3D node, including repeated join planes."""
    width = N//parts
    m, count = width+1, parts**3
    header = struct.pack('<i', count) + struct.pack('<iii', m, m, m)*count
    with path.open('rb') as stream:
        check(stream.read(len(header)) == header, f'{path}: unexpected block dimensions')
        for i in range(count):
            for d in range(3):
                start = (i//parts**d % parts)*width
                # Each coordinate repeats along faster directions, then tiles the slower ones.
                line = b''.join(struct.pack('<d', j/N)*m**d for j in range(start, start+m))
                check(stream.read(8*m**3) == line*m**(2-d), f'{path}: block {i+1} axis {d} differs')
        check(not stream.read(1), f'{path}: extra node data')


def grid_for(base, parts, solve):
    root = base/'grids'/str(parts**3)
    grid = root/'spatial_cube/fine'
    if solve:
        with (base/f'grid_{parts**3}.log').open('x') as log:
            subprocess.run([ROOT/'mesh/bin/box', 'spatial_cube', 'fine', root, *flags(parts)],
                           stdout=log, check=True)
            subprocess.run([ROOT/'mesh/bin/check', grid], stdout=log, check=True)
    meta = read_json(grid/'grid.json')
    rows = [' '.join(s.partition('#')[0].split()) for s in (grid/'grid.nmf').read_text().splitlines()]
    expected, names = topology(parts)
    check(meta['geometry'] == 'spatial_cube' and meta['level'] == 'fine' and meta['dimensions'] == 3
          and meta['kind'] == 'uniform' and meta['cells_total'] == N**3
          and meta['command'].split() == ['box', 'spatial_cube', 'fine', *flags(parts)]
          and meta['cells_per_block'] == [(N//parts)**3]*parts**3 and meta['names'] == names
          and [r for r in rows if r] == expected, f'{grid}: unexpected grid or block map')
    check_points(grid/'grid.x', parts)
    return grid


def memory(log, timer):
    def count(label):
        matches = re.findall(r'^\s*(\d+)\s+'+label+r'\s*$', log, re.MULTILINE)
        check(len(matches) <= 1, 'ambiguous memory measurement')
        return int(matches[0]) if matches else None
    rss = footprint = ''
    if timer:
        linux = timer == 'linux'
        size = count('maximum resident set size'+(' KiB' if linux else ''))
        check(size is not None, 'missing maximum resident set size')
        rss = size/(1024 if linux else 1024**2)
        peak = count('peak memory footprint')
        if not linux and peak is not None:
            footprint = peak/1024**2
    return dict(max_rss_MiB=rss, peak_footprint_MiB=footprint)


def launch(folder, grid, device, timer):
    cmd = [*TIMERS.get(timer, []), *SOLAR, '--case', CASE, '--grid', grid, '--out', folder,
           '--device', device, '--precision', 'single' if device == 'gpu' else 'double']
    with folder.with_suffix('.log').open('x') as out, folder.with_suffix('.stderr').open('x') as err:
        start = time.perf_counter()
        subprocess.run(cmd, cwd=ROOT, stdout=out, stderr=err, env=dict(os.environ, LC_ALL='C'), check=True)
        duration = time.perf_counter()-start
    with folder.with_suffix('.timing.json').open('x') as f:
        json.dump(dict(run=folder.name, process_s=duration), f)


def field(stream):
    values = array('f')
    values.fromfile(stream, N**3)
    if sys.byteorder != 'little':
        values.byteswap()
    return values


def check_frame(raw, volume):
    with raw.open('rb') as f:
        alpha = field(f)
        check(math.isclose(math.fsum(alpha)/N**3, volume, rel_tol=1e-6),
              f'{raw}: fraction disagrees with history')
        check(all(abs(a+b-1) < 1e-6 for a, b in zip(alpha, field(f))), f'{raw}: inconsistent fractions')
        for key in ('u', 'v', 'w', 'p'):
            check(all(map(math.isfinite, field(f))), f'{raw}: nonfinite {key}')
        check(field(f) == array('f', [1.])*N**3, f'{raw}: inactive cells')


def evaluate(folder, device, parts, timer):
    state = read_json(folder/'status.json')
    rows = full_history(folder, state, read_json(CASE)['dt_max'])
    axes = read_json(folder/'axes.json')
    check(all(axes[k] == [i/N for i in range(N+1)] for k in 'xyz'), f'{folder}: changed axes')
    check(state['closed'] and state['frames'] == FRAMES, f'{folder}: expected a closed five-frame run')
    for j in range(FRAMES):
        raw, t, step = frame_info(folder, state, j, FIELDS['lowspeed'])
        check(step < len(rows) and float(rows[step]['time']) == t == j*spatial.END/4,
              f'{folder}: snapshot {j} does not match history')
        check_frame(raw, float(rows[step]['volume1']))
    tol = 2e-5 if device == 'gpu' else 1e-9
    work = {}
    for kind in ('pressure', 'viscous'):
        iterations = [int(r[kind+'_iterations']) for r in rows]
        residuals = [float(r[kind+'_residual']) for r in rows]
        check(min(iterations) >= 0 and min(residuals) >= 0
              and max(residuals) == state['peak_'+kind+'_residual']
              and sum(v > tol for v in residuals) == state[kind+'_misses'],
              f'{folder}: inconsistent {kind} history')
        work[kind+'_iterations'] = sum(iterations)
        work['max_'+kind+'_iterations'] = max(iterations)
    timing = read_json(folder.with_suffix('.timing.json'))
    wall = state['wall_seconds']
    check(timing['run'] == folder.name and 0 < wall <= timing['process_s'] < math.inf,
          f'{folder}: inconsistent times')
    resources = memory(folder.with_suffix('.stderr').read_text() if timer else '', timer)
    row = spatial.evaluate(folder, N, 'cube', 'capillary', device, parts**3, CASE)
    spatial_ok = row.pop('passed')
    row.update(cells=N**3, precision=state['precision'], viscous_misses=state['viscous_misses'],
               pressure_refinements=state['pressure_refinements'], **work, solver_s=wall,
               mean_step_ms=1000*wall/state['steps'], process_s=timing['process_s'], **resources,
               spatial_passed=spatial_ok, passed=spatial_ok and state['pressure_misses'] == state['viscous_misses'] == 0)
    return row


def identical(a, b):
    """Compare bytes in bounded chunks without relying on filesystem timestamps."""
    with a.open('rb') as left, b.open('rb') as right:
        while True:
            data = left.read(1 << 20)
            if data != right.read(1 << 20):
                return False
            if not data:
                return True


def comparison(pair, metric, value, limit, detail=''):
    return dict(pair=pair, metric=metric, value=value, upper_limit=limit, detail=detail, passed=value < limit)


def block_checks(many, one):
    pair = f'{many.name} vs {one.name}'
    changed, metadata = [], []
    for j in range(FRAMES):
        name = f'fields_{j:06d}'
        if not identical(many/(name+'.bin'), one/(name+'.bin')):
            changed.append(j)
        if not identical(many/(name+'.json'), one/(name+'.json')):
            metadata.append(j)
    return [comparison(pair, 'changed_final_field', int(FRAMES-1 in changed), 1),
            comparison(pair, 'changed_fields', len(changed), 1, ' '.join(map(str, changed))),
            comparison(pair, 'changed_metadata', len(metadata), 1, ' '.join(map(str, metadata))),
            comparison(pair, 'changed_axes', int(not identical(many/'axes.json', one/'axes.json')), 1),
            comparison(pair, 'changed_history', int(not identical(many/'history.csv', one/'history.csv')), 1)]


def backend_checks(cpu, gpu, cpu_jump, gpu_jump):
    """Compare corresponding cells, independent of each backend's time-step schedule."""
    pair = f'{cpu.name} vs {gpu.name}'
    largest = speed2 = 0.
    for j in range(FRAMES):
        name = f'fields_{j:06d}.bin'
        with (cpu/name).open('rb') as left, (gpu/name).open('rb') as right:
            a, b = field(left), field(right)
            if j == 0:
                initial = math.fsum(a)
                check(initial > 0, 'empty initial sphere')
            final = math.fsum(abs(x-y) for x, y in zip(a, b))/initial
            largest = max(largest, final)
            # Skip the complementary fraction. Each component spans the full box.
            for f in (left, right):
                f.seek(4*N**3, 1)
            u, v, w = (field(left) for _ in range(3))
            x, y, z = (field(right) for _ in range(3))
            delta = max((a1-b1)**2 + (a2-b2)**2 + (a3-b3)**2
                        for a1, a2, a3, b1, b2, b3 in zip(u, v, w, x, y, z))
            speed2 = max(speed2, delta)
    return [comparison(pair, 'final_alpha_L1', final, .01),
            comparison(pair, 'max_alpha_L1', largest, .01),
            comparison(pair, 'max_velocity_over_U', math.sqrt(speed2)/spatial.U, .02),
            comparison(pair, 'mean_jump_difference_over_exact', abs(cpu_jump-gpu_jump)/spatial.JUMP, .02)]


def study(base, metal, timer, solve):
    grids = {p: grid_for(base, p, solve) for p in (SPLIT, 1)}
    rows, folders = {}, {}
    for device, parts in design(metal):
        key = device, parts
        folder = folders[key] = base/f'{device}_{parts**3}'
        print(folder.name, flush=True)
        if solve:
            launch(folder, grids[parts], device, timer)
        rows[key] = evaluate(folder, device, parts, timer)
    backend = 'gpu' if metal else 'cpu'
    checks = block_checks(folders[backend, SPLIT], folders[backend, 1])
    if metal:
        checks.extend(backend_checks(folders['cpu', SPLIT], folders['gpu', SPLIT],
                                     rows['cpu', SPLIT]['mean_jump_Pa'], rows['gpu', SPLIT]['mean_jump_Pa']))
    return list(rows.values()), checks


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out', type=Path, help='run in a new directory')
    mode.add_argument('--read', type=Path, help='rescore an archived batch')
    parser.add_argument('--results', type=Path, help='new output directory for --read')
    parser.add_argument('--metal', action='store_true', help='test both layouts on Metal plus a CPU reference')
    parser.add_argument('--measure', action='store_true', help='record solver memory using /usr/bin/time')
    args = parser.parse_args(argv)
    if bool(args.read) != bool(args.results) or (args.read and (args.measure or args.metal)):
        parser.error('use --out [--metal] [--measure] or --read with --results')
    if args.measure and (sys.platform not in TIMERS or not Path('/usr/bin/time').is_file()):
        parser.error('--measure requires macOS time or GNU time on Linux')
    base = (args.out or args.read).resolve()
    target = args.results or args.out
    if target.exists() or target.is_symlink() or (args.read and base in target.resolve().parents):
        parser.error('choose a new directory outside the archived batch')
    path = base/'plan.json'
    if args.out:
        base.mkdir(parents=True)
        with path.open('x') as f:
            json.dump(dict(metal=args.metal, timer=sys.platform if args.measure else ''), f)
    plan = read_json(path)
    check(type(plan['metal']) is bool and (plan['timer'] in TIMERS or plan['timer'] == ''), 'invalid run plan')
    rows, checks = study(base, plan['metal'], plan['timer'], bool(args.out))
    if args.read:
        target.mkdir(parents=True)
    spatial.write(target/'block_scale.csv', rows)
    spatial.write(target/'block_scale_checks.csv', checks)
    passed = all(r['passed'] for r in rows+checks)
    print('PASS' if passed else 'FAIL', target)
    return int(not passed)


if __name__ == '__main__':
    raise SystemExit(main())
