#!/usr/bin/env python3
"""Separate the effects of the prescribed incident speed and initial sphere composition."""
import argparse
import json
from pathlib import Path

if __package__:
    from . import shock_sphere as study
else:
    import shock_sphere as study

# Diagnostics made after the 8–70 µs upstream miss. This fixed 2 × 2 matrix does
# not replace any material in the primary comparison or optimize a fit window.
MATRIX = ((430, False), (420, False), (430, True), (420, True))
LEVEL = 'medium'
REFINEMENT = (('medium',.4), ('fine',.4), ('fine',.2), ('extra',.4))


def experiment(speed, pure):
    if (speed, pure) not in MATRIX:
        raise ValueError('unknown diagnostic condition')
    spec = json.loads(study.CASE.read_text())
    bubble, shock = (r['state'] for r in spec['initial']['regions'])
    if pure:
        # Pure-gas sound speed in Haas & Sturtevant (1987), section 6.1.
        bubble.update(m1=(5/3)*study.P0/1010**2, m2=0., alpha1=1.)
    if speed != 430:
        g, m2 = 1.4, (speed/study.A0)**2
        ratio = (g+1)*m2/((g-1)*m2+2)
        shock.update(m2=study.RHO0*ratio, velocity=[-speed*(1-1/ratio), 0., 0.],
                     pressure=study.P0*(1+2*g/(g+1)*(m2-1)))
    return spec


def plan(refine):
    """The two input studies share the same gas states and feature scorer."""
    if not refine:
        for speed,pure in MATRIX:
            tag = ('pure' if pure else 'mix')+str(speed)
            yield tag,LEVEL,speed,pure,experiment(speed,pure)
        return
    for level,cfl in REFINEMENT:
        for speed in (430,420):
            spec = experiment(speed,False)
            spec['cfl'] = cfl
            tag = f'mix{speed}_{level}'+('_half' if cfl==.2 else '')
            yield tag,level,speed,False,spec


def changes(runs,rows):
    """Signed differences at fixed mixture. All values refer to the same fit window."""
    tracks = {r['series']:r for r in rows if r['feature']=='upstream'}
    speeds = {(s['level'],s['cfl'],s['incident_input_m_s']):tracks[s['series']]['speed_m_s']
              for s in runs}
    def difference(a,b):
        return a-b if a!='' and b!='' else ''
    for run in runs:
        level,cfl,speed = run['level'],run['cfl'],run['incident_input_m_s']
        r = tracks[run['series']]
        values = [r[k] for k in ('level25_m_s','speed_m_s','level75_m_s')]
        mesh = {'fine':'medium','extra':'fine'}.get(level) if cfl==.4 else None
        yield dict(series=r['series'],level=level,cfl=cfl,incident_input_m_s=speed,
                   speed_m_s=values[1],threshold_span_m_s=max(values)-min(values) if '' not in values else '',
                   mesh_change_m_s=difference(values[1],speeds[mesh,cfl,speed]) if mesh else '',
                   cfl_change_m_s=difference(values[1],speeds[level,.4,speed]) if cfl==.2 else '',
                   input_change_m_s=difference(values[1],speeds[level,cfl,430]) if speed==420 else '',
                   numerical_issues=run['issues'],feature_issues=r['issues'])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out', type=Path, help='solve in a new directory')
    mode.add_argument('--read', type=Path, help='rescore an existing series')
    p.add_argument('--results', type=Path, help='new directory for the rescore')
    p.add_argument('--metal', action='store_true', help='use Metal single for the entire study')
    p.add_argument('--refine', action='store_true', help='vary grid, time step and shock speed at fixed mixture')
    args = p.parse_args()
    if bool(args.results) != bool(args.read):
        p.error('supply --read with --results, or --out alone')
    base = (args.out or args.read).resolve()
    target = (args.results or base).resolve()
    if target.exists() or (args.read and base in target.parents):
        p.error('choose a new destination outside the input series')
    design = list(plan(args.refine))
    if args.out:
        base.mkdir(parents=True)
    gpu = args.metal
    if args.read:
        expected = {tag for tag,*_ in design}
        if {f.parent.name for f in base.glob('*/status.json')} != expected:
            p.error('wrong archive or incomplete set of runs, check --refine')
        gpu = gpu or json.loads((base/design[0][0]/'status.json').read_text())['device'] == 'gpu'
    device = 'gpu' if gpu else 'cpu'
    runs, rows = [], []
    grids = set()
    for tag,level,speed,pure,spec in design:
        if args.out:
            case = base/(tag+'.json')
            case.write_text(json.dumps(spec, indent=2)+'\n')
            study.compute(base,tag,level,device,study.REFINED,case=case,reuse_grid=level in grids)
            grids.add(level)
        info, measured, final = study.assess(base,tag,level,device,spec,study.REFINED)
        del final
        issues = study.failures(info)
        if info['peak_cfl'] > spec['cfl']+1.e-6:
            issues.append('CFL limit')
        if any(r['speed_m_s'] == '' for r in measured):
            issues.append('unresolved measurement')
        info.update(incident_input_m_s=speed, air_mass_fraction=0. if pure else .28,
                    issues=' / '.join(issues))
        if args.refine:
            info.update(level=level,cfl=spec['cfl'])
        runs.append(info)
        rows.extend(measured)
        print(tag, info['issues'] or 'numerical checks pass',
              *[(r['feature'], r['speed_m_s'], r['issues']) for r in measured], flush=True)
    if args.read:
        target.mkdir(parents=True)
    stem = 'shock_sphere_refinement' if args.refine else 'shock_sphere_sensitivity'
    study.write(target/(stem+'.csv'), rows)
    study.write(target/(stem+'_runs.csv'), runs)
    if args.refine:
        study.write(target/(stem+'_changes.csv'),list(changes(runs,rows)))
    # This experiment is descriptive. Keep experimental misses in the speed
    # table. Unresolved tracks or failed numerical checks make the study invalid.
    return int(any(r['issues'] for r in runs))


if __name__ == '__main__':
    raise SystemExit(main())
