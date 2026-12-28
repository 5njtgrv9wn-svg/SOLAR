#!/usr/bin/env python3
"""Adelsberger case 1 in the full no-slip box. See docs/research/19-bubble-3d.md."""
import argparse
from array import array
import csv
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import sys

if __package__:
    from .bubble_shape import measure
    from .memory import read_grid
    from .provenance import ROOT, SOLAR, checked_run, full_history
    from .snapshots import FIELDS, check, frame_info
    from .spatial import invoke, write
else:
    from bubble_shape import measure
    from memory import read_grid
    from provenance import ROOT, SOLAR, checked_run, full_history
    from snapshots import FIELDS, check, frame_info
    from spatial import invoke, write

SIZES = dict(coarse=32, medium=48, fine=64, half=48, cpu=32)
DIAMETER = .5


def references():
    with (ROOT/'data/bubble_3d.csv').open() as file:
        rows = list(csv.DictReader(file))
    def values(row):
        return {k: float(v) for k, v in row.items() if k != 'source' and v}
    fixed = {float(r['time_s']): values(r) for r in rows if r['source'] == 'TMB580_L3'}
    maxima = {r['source']: values(r) for r in rows if r['source'].startswith('GNZ_')}
    check(set(fixed) == {1., 3.} and set(maxima) == {'GNZ_ALEn_SP','GNZ_Eulerian_SP'},
          'incomplete 3D benchmark references')
    return fixed, maxima


def spec(tag, metal):
    n = SIZES[tag]
    device = 'gpu' if metal and tag != 'cpu' else 'cpu'
    case = json.loads((ROOT/'cases/bubble_3d.json').read_text())
    case['dt_max'] = (.05 if tag == 'half' else .1)/n
    return n, device, case


def recipe(n):
    return ['--size','1','1','2','--cells',str(n),str(n),str(2*n),'--blocks','2','2','2','--any-count']


def solve(batch, tag, metal):
    n, device, case = spec(tag, metal)
    base = batch/'grids'/str(n)
    if not base.exists():
        invoke('mesh/bin/box', 'bubble_3d', 'coarse', base, *recipe(n))
    grid = base/'bubble_3d/coarse'
    invoke('mesh/bin/check', grid)
    study_grid(grid, n)
    source = batch/(tag+'.json')
    source.write_text(json.dumps(case, indent=2)+'\n')
    invoke(*SOLAR, '--case', source, '--grid', grid, '--out', batch/tag, '--device', device,
           '--precision', 'double' if device == 'cpu' else 'single', '--checkpoint')


def study_grid(grid, n):
    """A slip side changes the rise velocity. Check all patches, extents and joins."""
    meta = json.loads((grid/'grid.json').read_text())
    check(meta['command'].split() == ['box','bubble_3d','coarse',*recipe(n)],
          'wrong mesh recipe for the 3D bubble')
    dims, blocks, patches = read_grid(grid)
    m = n//2
    check(dims == (n,n,2*n) and blocks == [(m,m,n)]*8 and patches == 24, 'wrong box or decomposition')
    def face(b, side):
        x,y = [(m+1,m+1),(m+1,n+1),(n+1,m+1)][(side-1)//2]
        return f'{b} {side} 1 {x} 1 {y}'
    header, records = ['8'], []
    for b in range(1,9):
        header.append(f'{b} {m+1} {m+1} {n+1}')
        for bit, low in [(1,3),(2,5),(4,1)]:
            if (b-1) & bit:
                records.append('WALL '+face(b,low+1))
            else:
                records.append('WALL '+face(b,low))
                records.append(f'ONE_TO_ONE {face(b,low+1)} {face(b+bit,low)} FALSE')
    lines = [' '.join(row.partition('#')[0].split()) for row in (grid/'grid.nmf').read_text().splitlines()]
    lines = [row for row in lines if row]
    check(lines[:9] == header and sorted(lines[9:]) == sorted(records), 'wrong block map or wall type')


def read_field(raw, n, index):
    values = array('f')
    count = 2*n**3
    with raw.open('rb') as stream:
        stream.seek(index*count*4)
        values.fromfile(stream, count)
    if sys.byteorder != 'little':
        values.byteswap()
    return values


def frame(folder, state, history, f, n):
    raw,t,step = frame_info(folder,state,f,FIELDS['lowspeed'])
    check(step < len(history) and abs(t-f*.125) < 1e-11 and abs(t-float(history[step]['time'])) < 1e-11,
          f'{folder}: unexpected frame {f} time')
    a = read_field(raw, n, 0)
    w = read_field(raw, n, list(FIELDS['lowspeed']).index('w'))
    shape = measure(a, n)
    # Independent integrals on float32 snapshots. History uses the original face fields.
    v = shape['volume']
    z = math.fsum((k+.5)*math.fsum(a[k*n*n:(k+1)*n*n]) for k in range(2*n))/(v*n**4)
    u = math.fsum(alpha*speed for alpha,speed in zip(a,w))/(v*n**3)
    r = history[step]
    check(abs(v/float(r['volume1'])-1) < 1e-6 and abs(z-float(r['centroid_z'])) < 1e-6
          and abs(u-float(r['rise_speed'])) < 1e-6, f'{folder}: inconsistent snapshot integrals at {t}')
    return dict(time_s=t, step=step, z_m=z, speed_m_s=u, volume_m3=v, area_m2=shape['area'],
                sphericity=shape['sphericity'], initial_area_ratio=math.pi*DIAMETER**2/shape['area'],
                width_x_D=shape['dx']/DIAMETER, width_y_D=shape['dy']/DIAMETER,
                height_D=shape['dz']/DIAMETER)


def metrics(rows, frames):
    fixed, extrema = references()
    ref = extrema['GNZ_ALEn_SP']
    peak = max(rows,key=lambda r: float(r['rise_speed']))
    u, t, z = float(peak['rise_speed']), float(peak['time']), float(rows[-1]['centroid_z'])
    values = dict(peak_m_s=u, peak_s=t, peak_rel=u/ref['peak_m_s']-1, peak_delta_s=t-ref['peak_time_s'],
                  final_z_m=z, rise_m=z-float(rows[0]['centroid_z']), z_error_m=z-ref['final_z_m'])
    for at in (1,3):
        point = next(r for r in frames if abs(r['time_s']-at)<1e-11)
        velocity = float(rows[point['step']]['rise_speed'])
        values[f'speed_{at}_m_s'] = velocity
        values[f'speed_{at}_rel'] = velocity/fixed[at]['speed_m_s']-1
        values[f'area_ratio_error_{at}'] = point['initial_area_ratio']-fixed[at]['sphericity']
        values[f'height_{at}_rel'] = point['height_D']/fixed[at]['height_D']-1
        for axis in 'xy':
            values[f'width_{axis}_{at}_rel'] = point[f'width_{axis}_D']/fixed[at]['width_D']-1
    values['max_lateral_split_D'] = max(abs(p['width_x_D']-p['width_y_D']) for p in frames)
    values['timing_review'] = abs(values['peak_delta_s']) > .15
    values['reference_pass'] = (max(abs(values[f'speed_{at}_rel']) for at in (1,3)) <= .02
                                and abs(values['z_error_m']) <= .020 and abs(values['peak_rel']) <= .03)
    return values
def evaluate(batch, tag, metal):
    n, device, case = spec(tag, metal)
    folder = batch/tag
    study_grid(batch/'grids'/str(n)/'bubble_3d/coarse', n)
    state = checked_run(folder,case,device=device,level='coarse',blocks=8,shape=(n,n,2*n),spacing=1/n)
    check(state['frames'] == 25 and state['closed'] and not state['warnings'], f'{folder}: incomplete or open box')
    rows = full_history(folder,state,case['dt_max'])
    check(abs(float(rows[0]['centroid_z'])-.5)<1e-7 and float(rows[0]['max_speed'])==0,
          f'{folder}: incorrect initial state')
    frames = [dict(variant=tag, **frame(folder,state,rows,i,n)) for i in range(state['frames'])]
    v0 = state['initial_volume1']
    result = dict(variant=tag, device=device, N=n, cells=2*n**3, dt_max=case['dt_max'], steps=state['steps'],
                  **metrics(rows, frames))
    drift = max(abs(float(r['volume1'])/v0-1) for r in rows)
    initial = abs(v0/(math.pi*DIAMETER**3/6)-1)
    div = max(float(r['dt'])*float(r['max_divergence']) for r in rows)
    amin = min(float(r['alpha_min']) for r in rows)
    amax = max(float(r['alpha_max']) for r in rows)
    check(state['net_volume_in1'] == 0 and all(float(r['inflow1'])==0 for r in rows)
          and all(abs(float(r['volume1'])-v0-float(r['balance1'])) < 1e-13 for r in rows),
          f'{folder}: inconsistent closed-box budget')
    ok = (drift <= (1e-4 if device == 'gpu' else 1e-5) and initial <= 1e-6 and div < 1e-3
          and amin >= -1e-6 and amax <= 1+1e-6 and state['pressure_misses'] == state['viscous_misses'] == 0)
    # The finest mesh is compared to published values. Coarser comparisons are diagnostics.
    result.update(initial_volume_rel=initial, max_volume_rel=drift, max_dt_div=div, alpha_min=amin, alpha_max=amax,
                  pressure_misses=state['pressure_misses'], viscous_misses=state['viscous_misses'],
                  numerical_pass=ok, passed=ok and (tag!='fine' or result['reference_pass']))
    print(tag, f"u1 {result['speed_1_m_s']:.6f} u3 {result['speed_3_m_s']:.6f} "
          f"peak {result['peak_m_s']:.6f} at {result['peak_s']:.5f} z3 {result['final_z_m']:.6f}",
          'PASS' if result['passed'] else 'FAIL', flush=True)
    return result, frames


def comparisons(summary):
    by_tag = {s['variant']:s for s in summary}
    checks = []
    for change, base, other, limit in [('grid','coarse','medium',None), ('grid','medium','fine',.01),
                                       ('step','medium','half',.005), ('device','cpu','coarse',.005)]:
        if base in by_tag and other in by_tag:
            delta = {k+'_rel': by_tag[base][k]/by_tag[other][k]-1
                     for k in ('speed_1_m_s','speed_3_m_s','rise_m')}
            ok = limit is None or max(map(abs,delta.values())) <= limit
            checks.append(dict(change=change, base=base, other=other, **delta, limit=limit, passed=ok))
    return checks


def main():
    p = argparse.ArgumentParser(description=__doc__)
    g = p.add_mutually_exclusive_group()
    g.add_argument('--out',type=Path,help='new folder for calculation and results')
    g.add_argument('--read',type=Path,help='existing calculation to score without running the solver')
    p.add_argument('--metal',action='store_true',help='Metal series plus CPU double at N=32')
    p.add_argument('--results',type=Path,help='new results folder for --read')
    p.add_argument('--variants',nargs='+',choices=tuple(SIZES),help='score or run only part of the study')
    a = p.parse_args()
    if bool(a.read) != bool(a.results):
        p.error('--read and --results are required together')
    tags = list(dict.fromkeys(a.variants or [t for t in SIZES if a.metal or t != 'cpu']))
    if not a.metal and 'cpu' in tags:
        p.error('cpu is the extra double run for --metal')
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    batch = (a.read or a.out or ROOT/'runs/bubble_3d'/stamp).resolve()
    results = (a.results or batch).resolve()
    results.mkdir(parents=True)
    print('Reading' if a.read else 'Running', batch, flush=True)
    summary, frames = [], []
    for tag in tags:
        if not a.read:
            solve(batch,tag,a.metal)
        result, snapshots = evaluate(batch,tag,a.metal)
        summary.append(result)
        frames.extend(snapshots)
    write(results/'bubble_3d.csv', summary)
    write(results/'bubble_3d_frames.csv', frames)
    checks = comparisons(summary)
    if checks:
        write(results/'bubble_3d_changes.csv', checks)
    ok = all(r['passed'] for r in summary+checks)
    label = 'subset' if a.variants else 'full study'
    print('PASS' if ok else 'FAIL', label, results, flush=True)
    return int(not ok)


if __name__ == '__main__':
    sys.exit(main())
