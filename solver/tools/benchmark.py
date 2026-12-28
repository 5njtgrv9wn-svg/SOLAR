#!/usr/bin/env python3
"""Run and score SOLAR's Hysing bubble series. See docs/research/09-bubble.md."""
import argparse
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
import sys

if __package__:
    from .provenance import SOLAR, checked_run, full_history
else:
    from provenance import SOLAR, checked_run, full_history

ROOT = Path(__file__).resolve().parents[2]
LEVELS = ('coarse', 'medium', 'fine')
KEYS = ('circularity_min', 't_min_s', 'rise_max_m_s', 't_max_s', 'centroid_z_end_m')


def specification(name, tag):
    if name not in ('hysing1', 'hysing2') or tag not in (*LEVELS, 'medium-half', 'medium-metal'):
        raise ValueError('unknown Hysing case or series')
    level = tag.split('-')[0]
    n = 32 * 2 ** LEVELS.index(level)
    case = json.loads((ROOT / 'cases' / (name + '.json')).read_text())
    case['dt_max'] = (.05 if tag == 'medium-half' else .1) / n
    return case, level, n, 'gpu' if tag == 'medium-metal' else 'cpu'


def summarize(folder, tag, name=None):
    if name is None:
        name = json.loads((folder / 'case.json').read_text())['name']
    case, level, n, device = specification(name, tag)
    s = checked_run(folder, case, device=device, level=level, blocks=4,
                    shape=(n, 1, 2*n), spacing=1/n)
    if s['time'] != 3:
        raise ValueError(f'{folder}: Hysing comparison requires 3 seconds')
    data = full_history(folder, s, case['dt_max'])
    circ = min((r for r in data if r['circularity']), key=lambda r: float(r['circularity']), default=None)
    rise = max(data, key=lambda r: float(r['rise_speed']))
    missing = sum(not r['circularity'] for r in data)
    fields = (float(circ['circularity']), float(circ['time'])) if circ else ('', '')
    vals = fields + (float(rise['rise_speed']), float(rise['time']), float(data[-1]['centroid_z']))
    drift = s['max_abs_balance1'] / s['initial_volume1']
    ok = drift <= (1e-4 if s['precision'] == 'single' else 1e-5) and s['alpha_min'] >= -1e-6 and s['alpha_max'] <= 1.000001
    return dict(series=tag, cells=s['cells'], steps=s['steps'], precision=s['precision'], device=s['device'],
                max_rel_volume_error=drift, **dict(zip(KEYS, vals)), missing_contours=missing, alpha_min=s['alpha_min'],
                alpha_max=s['alpha_max'], peak_divergence=s['peak_divergence'], pressure_misses=s['pressure_misses'],
                viscous_misses=s['viscous_misses'], budget_ok=int(ok))


def score(rows, name):
    by_name = {row['series']: row for row in rows}
    bad = [r['series'] + ' budget or bounds' for r in rows if not r['budget_ok']]
    if name == 'hysing2':
        print('Stress test only. No unique breakup reference.')
        return bad
    with open(ROOT / 'data/hysing.csv') as f:
        ref = next(csv.DictReader(row for row in f if not row.startswith('#')))
    bad.extend(r['series'] + ' open contour' for r in rows if r['missing_contours'])
    for key in KEYS:
        goal = float(ref[key])
        if 'fine' in by_name:
            value = by_name['fine'][key]
            abs_limit = {'t_min_s': .15, 't_max_s': .08}.get(key, .01 * abs(goal))
            if value == '' or abs(value - goal) > abs_limit:
                bad.append('fine ' + key)
        if key.startswith('t_') or 'medium' not in by_name:
            continue
        for tag in ('medium-half', 'medium-metal'):
            if tag in by_name:
                value, base = by_name[tag][key], by_name['medium'][key]
                if not base or not value or abs(value / base - 1) > .005:
                    bad.append(tag + ' ' + key)
    if not set(LEVELS + ('medium-half', 'medium-metal')).issubset(by_name):
        print('Partial series. Use --comparisons with all levels to run every acceptance check.')
    return bad


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('case', choices=('hysing1', 'hysing2'))
    p.add_argument('--levels', nargs='+', choices=LEVELS, default=LEVELS)
    p.add_argument('--comparisons', action='store_true', help='add half-step CPU and Metal single on medium')
    p.add_argument('--half-step', action='store_true', help='add just the half-step CPU run on medium')
    p.add_argument('--out', type=Path, help='new folder. Default runs/CASE/<UTC timestamp>')
    p.add_argument('--summary-only', action='store_true', help='re-evaluate completed work under --out')
    a = p.parse_args()
    out = a.out.resolve() if a.out else ROOT / 'runs' / a.case / datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    print("Study directory:",out,flush=True)
    if not a.summary_only:
        out.mkdir(exist_ok=False, parents=True)
    plan = list(dict.fromkeys(a.levels))
    if a.comparisons or a.half_step:
        if 'medium' not in a.levels:
            p.error('comparison runs need the medium grid')
        plan.append('medium-half')
        if a.comparisons:
            plan.append('medium-metal')
    rows = []
    for tag in plan:
        folder = out / tag
        if not a.summary_only:
            src, level, _, device = specification(a.case, tag)
            print('Running', tag, flush=True)
            grid = out / 'grids' / src['grid'] / level
            if not grid.exists():
                subprocess.run([ROOT / 'mesh/bin/box', src['grid'], level, out / 'grids',
                                '--size', '1', '2', '--cells', '32', '64', '--blocks', '2', '2',
                                '--side', 'xmin=SLIP_WALL', '--side', 'xmax=SLIP_WALL'], check=True)
                subprocess.run([ROOT / 'mesh/bin/check', grid], check=True, stdout=subprocess.DEVNULL)
            casefile = out / (tag + '.json')
            casefile.write_text(json.dumps(src, indent=2) + '\n')
            with (out / (tag + '.log')).open('w') as log:
                subprocess.run([*SOLAR, '--case', casefile, '--grid', grid, '--out', folder,
                                '--device', device], check=True, stdout=log)
        row = summarize(folder, tag, a.case)
        rows.append(row)
        print(tag, *(round(row[k], 6) if row[k] != '' else '-' for k in KEYS), 'budget', '%.3g' % row['max_rel_volume_error'], flush=True)
    with (out / 'summary.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    bad = score(rows, a.case)
    print('Outside limits:', ', '.join(bad) if bad else 'none')
    return int(bool(bad))


if __name__ == '__main__':
    sys.exit(main())
