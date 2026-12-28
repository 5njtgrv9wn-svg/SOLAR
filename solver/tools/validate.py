#!/usr/bin/env python3
"""Repeat the integrated verification and validation studies, preserving every run."""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

if __package__:
    from .provenance import DATABASE
else:
    from provenance import DATABASE

ROOT = Path(__file__).resolve().parents[2]
TOOLS = ROOT/'solver/tools'
NAMES = ('hysing1','hysing2','dambreak','rheology','oil_drop','spatial','tubes','shock_bubble','shock_3d')
EXTRA = ('settling','large_drop','bubble_3d','shock_sphere','deformation','planar_impact','pair_drop','block_scale')
COUNTS = dict(hysing1=(4,5),hysing2=(3,3),dambreak=(2,3),rheology=(10,12),oil_drop=(4,6),
              spatial=(9,17),tubes=(12,12),shock_bubble=(2,3),shock_3d=(6,12),
              settling=(5,5),large_drop=(1,1),bubble_3d=(4,5),shock_sphere=(3,4),deformation=(3,5),
              planar_impact=(12,24),pair_drop=(22,44),block_scale=(2,3))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, help='new folder for runs, study logs and compact results')
    p.add_argument('--metal', action='store_true', help='include Apple GPU checks and run the finer gas shock case there')
    group = p.add_mutually_exclusive_group()
    group.add_argument('--extended', action='store_true', help='run standard and optional studies, including the known sphere discrepancy')
    group.add_argument('--only', choices=NAMES+EXTRA, nargs='+', help='restrict to selected studies')
    p.add_argument('--measure', action='store_true', help='measure process memory for large_drop and block_scale on macOS')
    a = p.parse_args()
    names = list(dict.fromkeys(a.only or (NAMES+EXTRA if a.extended else NAMES)))
    if a.measure and (sys.platform!='darwin' or not set(names)&{'large_drop','block_scale'}):
        p.error('--measure needs large_drop or block_scale on macOS')
    out = (a.out or ROOT/'runs/validation'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')).resolve()
    out.mkdir(parents=True, exist_ok=False)
    results = out/'results'
    results.mkdir()
    print('Results directory:',results,flush=True)
    status = dict(metal=a.metal,requested=names,expected_runs=sum(COUNTS[n][int(a.metal)] for n in names),
                  studies={},passed=False)

    def save():
        (out/'progress.tmp').write_text(json.dumps(status,indent=2)+'\n')
        (out/'progress.tmp').replace(out/'progress.json')

    def job(name, script, flags):
        before=time.monotonic()
        with (out/(name+'.log')).open('w') as log:
            rc=subprocess.run([sys.executable,TOOLS/(script+'.py'),*flags],cwd=ROOT,
                              env=dict(os.environ, SOLAR_FLUIDS=str(DATABASE)),
                              stdout=log,stderr=subprocess.STDOUT).returncode
        seconds=time.monotonic()-before
        status['studies'][name]=dict(seconds=round(seconds,2),returncode=rc)
        print('FAIL' if rc else 'pass', name, f'{seconds:.1f} s', 'see '+str(out/(name+'.log')) if rc else '',flush=True)
        save()
        return rc == 0

    save()
    passed=set()
    for name in names:
        folder=out/name
        flags=['--out',folder]
        script=name
        if name.startswith('hysing'):
            script='benchmark'
            flags.append(name)
            if name=='hysing1':
                flags.append('--comparisons' if a.metal else '--half-step')
        elif name=='shock_bubble':
            if not a.metal:
                flags.append('--cpu-only')
        elif a.metal and name not in ('tubes','settling'):
            flags.append('--metal')
        if a.measure and name in ('large_drop','block_scale'):
            flags.append('--measure')
        ok=job(name,script,flags)
        actual=sum(1 for _ in folder.rglob('status.json'))
        expected=COUNTS[name][int(a.metal)]
        status['studies'][name].update(actual_runs=actual,expected_runs=expected)
        if actual!=expected:
            print(f'FAIL {name} produced {actual} runs, expected {expected}',flush=True)
            status['studies'][name]['returncode']=1
        elif ok:
            passed.add(name)
        save()
        for data in sorted(folder.glob('*.csv')):
            shutil.copyfile(data, results/(name+'.csv' if data.name=='summary.csv' else data.name))
    if {'hysing1','hysing2','dambreak'}<=passed:
        job('interfaces','interfaces',['--hysing1',out/'hysing1','--hysing2',out/'hysing2','--dam',out/'dambreak','--out',results])
    if {'shock_bubble','tubes'}<=passed:
        job('shock_plots','shock_plots',['--bubble',out/'shock_bubble','--tubes',out/'tubes','--out',results])
    if 'rheology' in passed:
        job('rheology_plot','rheology_plot',['--read',out/'rheology','--out',results/'rheology.svg'])
    if 'settling' in passed:
        job('settling_plot','settling_plot',['--read',out/'settling','--out',results/'settling.svg'])
    if 'bubble_3d' in passed:
        job('bubble_3d_plot','bubble_3d_plot',['--read',out/'bubble_3d','--out',results/'bubble_3d.svg'])
    if 'deformation' in passed:
        job('deformation_plot','deformation_plot',['--read',out/'deformation','--out',results/'deformation.svg',
                                                    '--projection',results/'water-depth.svg'])
    # Display the prespecified misses too. The study's nonzero return code
    # remains in progress.json and still fails the batch.
    if 'shock_sphere' in names and (out/'shock_sphere/shock_sphere_runs.csv').is_file():
        job('shock_sphere_plot','shock_sphere_plot',['--read',out/'shock_sphere','--out',results/'shock_sphere.svg'])
    runs=[json.loads(p.read_text()) for p in out.rglob('status.json')]
    complete=sum(r['status']=='complete' for r in runs)
    status.update(pressure_refinements=sum(r.get('pressure_refinements',0) for r in runs),
                  completed_runs=complete,failed_runs=len(runs)-complete,
                  pressure_misses=sum(r.get('pressure_misses',0) for r in runs),
                  viscous_misses=sum(r.get('viscous_misses',0) for r in runs),
                  passed=all(x['returncode']==0 for x in status['studies'].values())
                         and complete==len(runs)==status['expected_runs'])
    status['passed'] &= status['pressure_misses']==status['viscous_misses']==0
    save()
    print(f"{complete} runs complete, {len(runs)-complete} incomplete. Linear solve tolerance misses",
          status['pressure_misses'],'pressure,',status['viscous_misses'],'viscous.')
    return int(not status['passed'])


if __name__ == '__main__':
    sys.exit(main())
