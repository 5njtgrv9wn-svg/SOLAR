#!/usr/bin/env python3
"""Reconcile vertical displacement with time-integrated phase velocity in closed tanks."""
import argparse
from array import array
import csv
import math
from pathlib import Path
import sys

if __package__:
    from . import benchmark, bubble_3d, settling
    from .provenance import checked_run, full_history
    from .snapshots import FIELDS, check, coordinates, frame_info, read_json
else:
    import benchmark, bubble_3d, settling
    from provenance import checked_run, full_history
    from snapshots import FIELDS, check, coordinates, frame_info, read_json


def displacement(samples):
    """Compare all prefixes of a sequence of (time, height, mean velocity) samples."""
    t, z0, w = samples[0]
    check(t == 0 and len(samples) > 1 and math.isfinite(w+z0), 'bad initial point or missing history')
    left = right = peak = peak_t = 0.
    for u, z, v in samples[1:]:
        check(u > t and all(map(math.isfinite,(u,z,v))), 'nonfinite or non-increasing trajectory')
        left += (u-t)*w
        right += (u-t)*v
        dz = z-z0
        mismatch = .5*(left+right)-dz
        if abs(mismatch) > peak:
            peak, peak_t = abs(mismatch),u
        t, w = u,v
    check(all(map(math.isfinite,(left,right,dz,peak))), 'unrepresentable displacement')
    return dict(delta_z_m=dz,integral_m=.5*(left+right),left_error_m=left-dz,right_error_m=right-dz,
                trap_error_m=mismatch,peak_abs_m=peak,peak_time_s=peak_t,
                peak_rel=peak/abs(dz) if dz else '')


def cell_weights(axes,axisymmetric):
    """Cross section of each cell in i-fastest order and the slabbing in z."""
    x,y,z = axes
    dx,dy,dz = [[b-a for a,b in zip(v,v[1:])] for v in axes]
    if axisymmetric:
        check(len(dy)==1 and x[0]>=0, 'expected a radial plane')
        area = [math.pi*(b+a)*h for a,b,h in zip(x,x[1:],dx)]
    else:
        area = [a*b for b in dy for a in dx]
    return area,[(a+.5*h,h) for a,h in zip(z,dz)]


def moments(a,w,weights):
    area,bands = weights
    n = len(area)
    check(n*len(bands)==len(a)==len(w), 'unexpected field size')
    volumes,heights,fluxes = [],[],[]
    for k,(z,h) in enumerate(bands):
        first = k*n
        m = [b*v for b,v in zip(area,a[first:first+n])]
        vol = h*math.fsum(m)
        volumes.append(vol)
        heights.append(z*vol)
        fluxes.append(h*math.fsum(x*v for x,v in zip(m,w[first:first+n])))
    total = math.fsum(volumes)
    check(math.isfinite(total) and total>0, 'nonpositive or invalid phase volume')
    return total,math.fsum(heights)/total,math.fsum(fluxes)/total


def snapshots(folder,s,rows):
    fields = FIELDS['lowspeed']
    weights = cell_weights(coordinates(folder,s,collapse=False),s['axisymmetric'])
    maxima = [0.,0.,0.]
    previous = -1
    for i in range(s['frames']):
        raw,t,step = frame_info(folder,s,i,fields)
        check(previous<step<len(rows) and (i>0 or step==0) and t==float(rows[step]['time']),
              f'{folder}: frame {i} has inconsistent time or step')
        previous = step
        with raw.open('rb') as f:
            def read(name):
                f.seek(4*s['cells']*list(fields).index(name))
                q = array('f')
                q.fromfile(f,s['cells'])
                if sys.byteorder!='little':
                    q.byteswap()
                return q
            a = read('alpha1')
            check(all(-1.e-6<=v<=1+1.e-6 for v in a) and all(v==1 for v in read('active')),
                  f'{folder}: invalid fraction or unexpected solid at {i}')
            v,z,w = moments(a,read('w'),weights)
        row = rows[step]
        errors = [abs(v/float(row['volume1'])-1),abs(z-float(row['centroid_z'])),
                  abs(w-float(row['rise_speed']))]
        check(all(e<=1.e-6 for e in errors),f'{folder}: inconsistent snapshot {i}, errors {errors}')
        maxima = list(map(max,maxima,errors))
    return dict(snapshot_v_rel=maxima[0],snapshot_z_m=maxima[1],snapshot_w_m_s=maxima[2])


def evaluate(folder):
    """Only use the closed, nonperiodic rising and settling study recipes."""
    tag = folder.name
    batch = folder.parent
    name = read_json(folder/'case.json')['name']
    if name in ('hysing1','hysing2'):
        case,level,n,device = benchmark.specification(name,tag)
        s = checked_run(folder,case,device=device,level=level,blocks=4,shape=(n,1,2*n),spacing=1/n)
    elif name=='bubble_3d':
        n,device,case = bubble_3d.spec(tag,read_json(folder/'status.json')['device']=='gpu')
        bubble_3d.study_grid(batch/'grids'/str(n)/'bubble_3d/coarse',n)
        s = checked_run(folder,case,device=device,level='coarse',blocks=8,shape=(n,n,2*n),spacing=1/n)
    elif name=='settling':
        case,shape,h,_,flags = settling.spec(tag)
        lines = settling.study_grid(batch/'grids'/tag/'settling/coarse',shape,flags)
        s = checked_run(folder,case,device='cpu',level='coarse',blocks=8,shape=shape,
                        spacing=h,stretched_lines=lines)
    else:
        raise ValueError(f'{name}: expected hysing1, hysing2, bubble_3d or settling')
    check(s['closed'] and not s['transport_only'], 'expected a closed tank')
    rows = full_history(folder,s,case.get('dt_max',math.inf))
    check(all(float(r['volume1'])>0 and float(r['inflow1'])==0 for r in rows),
          'missing phase or nonzero inflow')
    points = [tuple(float(r[k]) for k in ('time','centroid_z','rise_speed')) for r in rows]
    return dict(study=name,variant=tag,device=s['device'],cells=s['cells'],steps=s['steps'],
                frames=s['frames'],time_s=s['time'],**displacement(points),**snapshots(folder,s,rows))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('runs',nargs='+',type=Path,help='named run directories in their original study folders')
    p.add_argument('--out',required=True,type=Path,help='new summary CSV')
    a=p.parse_args()
    if a.out.exists() or a.out.is_symlink() or a.out.suffix.lower()!='.csv':
        p.error('choose a new CSV file')
    try:
        rows=[]
        for path in a.runs:
            row = evaluate(path)
            key = ('study','variant','device')
            check(all(any(r[k]!=row[k] for k in key) for r in rows),f'duplicate run {path}')
            rows.append(row)
            print(row['study'],row['variant'],row['device'],'peak mismatch %.7g m'%row['peak_abs_m'])
        a.out.parent.mkdir(parents=True,exist_ok=True)
        with a.out.open('x',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    except (OSError,EOFError,TypeError,ValueError,ArithmeticError,IndexError,KeyError,csv.Error) as error:
        p.error(str(error))


if __name__=='__main__':
    main()
