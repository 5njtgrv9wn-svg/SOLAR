#!/usr/bin/env python3
"""Check the extended drop recipe and single-precision pressure refinement."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'solver/tools'))
from settling import (VARIANTS, SOLAR, spec, experiment, slope, station_slope, station_result,
                      largest_ratio, mean_velocity, phase_statistics, morphology, study_grid)


def test_scoring():
    R, speed = experiment()
    assert abs(R-.00415)<1e-12 and speed==.0275
    t=[0,.13,.39,.7,.82,1.0]
    y=[.008+speed*x for x in t]
    assert abs(slope(t,y,.13,1)-speed)<1e-12
    assert abs(station_slope(t,y,.011,.031)-speed)<1e-12
    assert abs(station_slope(t,y,y[1],y[-2])-speed)<1e-12
    # Interpolate between samples, including an exact hit on the right.
    assert abs(station_slope([0,1,2,3],[0,1,2,4],.5,4)-slope([.5,1,2,3],[.5,1,2,4],.5,3))<1e-14
    for stops in [[0,.24,.25,.249,.27],[0,.24,.25,.255]]:
        try:
            station_slope(list(range(len(stops))),stops)
        except ValueError:
            pass
        else:
            raise AssertionError('invalid trajectory accepted')
    assert largest_ratio([0,3,4,6])==3
    rows=[dict(time=x,rise_speed=-x) for x in t]
    assert abs(mean_velocity(rows,.2)-.6)<1e-12
    # A ramp on unequal steps, including a clipped first time interval.
    avg,lo,hi,rms = phase_statistics(rows,.2)
    assert abs(avg-.6)<1e-12 and abs(lo-.2)<1e-12 and hi==1
    assert abs(rms-.8/math.sqrt(12))<1e-12
    # Four full oscillations leave the split slopes and mean unchanged.
    t=[i*.001 for i in range(801)]
    omega=2*math.pi/.2
    distance=[speed*(x+.2*(1-math.cos(omega*x))/omega) for x in t]
    rows=[dict(time=x,rise_speed=-speed*(1+.2*math.sin(omega*x))) for x in t]
    avg,lo,hi,rms = phase_statistics(rows,0)
    assert abs(slope(t,distance,0,.4)-slope(t,distance,.4,.8))<1e-12
    assert abs(slope(t,distance,0,.8)-avg)<1e-12
    assert abs(lo/speed-.8)<1e-12 and abs(hi/speed-1.2)<1e-12
    assert abs(rms/speed-.2/math.sqrt(2))<2e-5
    t=[i/10 for i in range(101)]
    assert station_result('base',t,[speed*x for x in t],speed)==(None,'not_required')
    assert station_result('long',t,[.0253*x for x in t],speed)==(None,'insufficient_travel')
    for v,expected in [(speed,'pass'),(.031,'outside_tolerance')]:
        measured,status=station_result('long',t,[v*x for x in t],speed)
        assert abs(measured-v)<1e-12 and status==expected


def test_mesh(root):
    case, shape, h, _, flags = spec('base')
    case.update(t_end=.001,output=dict(every=.001))
    source=root/'case.json'
    source.write_text(json.dumps(case))
    grid=root/'settling/coarse'
    subprocess.run([ROOT/'mesh/bin/box','settling','coarse',root,*flags],check=True)
    lines=study_grid(grid,shape,flags)
    assert max(abs(v-h) for v in [lines['x'][1],lines['y'][1]])<1e-12
    assert spec('long')[1][-1]>spec('base')[1][-1]
    assert len({str(spec(v)) for v in VARIANTS})==len(VARIANTS)
    # Swap two physical types while preserving their counts and the recipe.
    path=grid/'grid.nmf'
    original=path.read_text()
    swapped=original.replace('WALL 1 1 ', 'SLIP_WALL 1 1 ').replace('SLIP_WALL 7 2 ', 'WALL 7 2 ')
    assert swapped!=original and swapped.count('SLIP_WALL')==original.count('SLIP_WALL')
    try:
        for invalid,reason in [(swapped,'boundary'),(original.replace('FALSE','TRUE',1),'joins')]:
            path.write_text(invalid)
            try:
                study_grid(grid,shape,flags)
            except ValueError as e:
                assert reason in str(e)
            else:
                raise AssertionError('altered grid.nmf accepted')
    finally:
        path.write_text(original)
    return source,grid,lines


def test(root, metal):
    test_scoring()
    source,grid,lines=test_mesh(root)
    R,_=experiment()
    out=root/'result'
    subprocess.run([*SOLAR,'--case',source,'--grid',grid,'--device','gpu' if metal else 'cpu',
                    '--precision','single','--out',out],check=True)
    status=json.loads((out/'status.json').read_text())
    assert status['status']=='complete' and status['pressure_misses']==status['viscous_misses']==0
    assert status['peak_pressure_residual']<=2e-5 and status['peak_divergence']<2e-4
    with (out/'history.csv').open() as f:
        hist=list(csv.DictReader(f))
    assert sum(int(r['pressure_refined']) for r in hist)==status['pressure_refinements']
    for row in hist:
        a,b=float(row['first_pressure_residual']),float(row['pressure_residual'])
        if int(row['pressure_refined']):
            assert a>2e-5 and b<a
    assert abs(status['initial_volume1']/(4*math.pi*R**3/3)-1)<1e-9
    aspect,count,_,_,_=morphology(out/'fields_000001.bin',lines)
    assert count==1 and abs(aspect-1)<.01
    print('ok  settling inputs, stretched axes, hydrostatic pressure residual and shape',
          status['pressure_refinements'],'refinements')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--metal',action='store_true')
    with tempfile.TemporaryDirectory() as workspace:
        test(Path(workspace),ap.parse_args().metal)
