#!/usr/bin/env python3
"""Pack SOLAR x-z slices into a self-contained interactive field viewer."""
import argparse
import array
import base64
import csv
import json
import math
from pathlib import Path
import sys
import zlib

if __package__:
    from .snapshots import FIELDS as SCHEMA, check as verify, coordinates, frame_info, read_json
else:
    from snapshots import FIELDS as SCHEMA, check as verify, coordinates, frame_info, read_json

FIELDS = ('alpha1', 'u', 'v', 'w', 'p', 'active')


def histories(folder, record):
    """Keep the exact frame values and each time bin's two extrema."""
    source=folder/'history.csv'
    if not source.is_file():
        return []
    settling=record['mode']=='lowspeed' and record['name']=='settling'
    series={
        'max_speed':('Maximum speed','m/s'),
        'centroid_z':('Phase 1 centroid height','m'),
        'rise_speed':('Phase 1 vertical velocity','m/s'),
        'circularity':('Circularity',''),
        'front_x':('Front position','m'),
        'kinetic_energy':('Kinetic energy','J'),
        'jump':('Phase pressure difference','Pa'),
        'balance1':('Phase 1 volume balance','m³'),
        'min_pressure':('Minimum pressure','Pa'),
        'balance_energy':('Energy balance','J'),
        'balance_mass1':('Phase 1 mass balance','kg'),
    }
    default=['max_speed','balance_energy']
    if record['mode']=='lowspeed':
        default=['centroid_z','rise_speed']
        if settling:
            series['rise_speed']=('Drop velocity ↓','mm/s')
            series['centroid_z']=('Drop travel','mm')
            default=['rise_speed','centroid_z']
        elif record['name']=='dambreak':
            default=['front_x','max_speed']
        elif record['name'].startswith(('spatial_','drop_roth_')):
            default=['jump','centroid_z' if record['name'].startswith('spatial_') else 'max_speed']
    frames={frame['step']:frame['t'] for frame in record['frames']}
    picks={name:[] for name in series}
    extrema={name:{} for name in series}
    last_step=last_time=-1
    with source.open(encoding='utf-8') as f:
        for row in csv.DictReader(f):
            step,t=int(row['step']),float(row['time'])
            verify(step>last_step and last_time<t<=record['time'] and t>=0,'invalid history sequence')
            if last_step==-1:
                verify(step==0 and t==0,'missing initial history')
                z0=float(row.get('centroid_z') or 0) if settling else 0.
            last_step,last_time=step,t
            if step in frames:
                verify(t==frames[step],'history time does not match frame')
                del frames[step]
                save=True
            else:
                save=False
            bucket=int(600*t/record['time']) if record['time'] else 0
            for key in list(series):
                if key=='jump' and row.get('pressure1') and row.get('pressure2'):
                    y=float(row['pressure1'])-float(row['pressure2'])
                elif row.get(key):
                    y=float(row[key])
                    if key=='rise_speed' and settling:
                        y=-1000*y
                    if key=='centroid_z' and settling:
                        y=1000*(z0-y)
                else:
                    del series[key]
                    continue
                verify(math.isfinite(y),'nonfinite history sample')
                if save:
                    picks[key].append([t,y])
                point=(t,y)
                pair=extrema[key].setdefault(bucket,[point,point])
                if y<pair[0][1]:
                    pair[0]=point
                if y>pair[1][1]:
                    pair[1]=point
    verify(not frames and last_step==record['steps'],'history missing saved frames')
    result=[]
    for key in dict.fromkeys([*default,*series]):
        if key not in series:
            continue
        label,unit=series[key]
        points={t:y for pair in extrema[key].values() for t,y in pair}
        points.update(picks[key])
        result.append(dict(label=label,unit=unit,samples=sorted(points.items()),values=[y for _,y in picks[key]]))
    return result


def pack(folder, y=None, stride=1):
    status = read_json(folder/'status.json')
    verify(status['status']=='complete','select a completed run')
    verify(status['mode'] in SCHEMA, 'unknown flow mode')
    schema = SCHEMA[status['mode']]
    x,axis_y,z = coordinates(folder,status,collapse=False)
    nx, ny, nz = status['shape']
    j = ny//2 if y is None else y
    verify(0<=j<ny,'y-index outside this run')
    verify(nz>1 and nx>1,'use solution.csv for 1-D shock tubes')
    verify(stride>=1,'invalid stride')
    cases = [f['id'] for f in status['fluids']]
    record = dict(name=status['name'],fluids=cases,mode=status['mode'],shape=[nx,ny,nz],x=x,z=z,
                  blocks=status['blocks'],cells=status['cells'],device=status['device'],precision=status['precision'],
                  axisymmetric=status.get('axisymmetric',False),j=j,time=status['time'],steps=status['steps'],
                  y=(axis_y[j]+axis_y[j+1])/2,frames=[],ranges=[[0,1],[math.inf,-math.inf],[0,0],[0,0],[0,0],[0,0]])
    count = status['frames']
    fields=FIELDS
    if status['mode']=='compressible':
        fields+=('rho','E')
        record['ranges'].extend([[math.inf,-math.inf],[math.inf,-math.inf]])
    verify(count>=1, 'no snapshots')
    for fi in sorted(set(range(0,count,stride))|{count-1}):
        raw,t,step = frame_info(folder,status,fi,schema)
        if record['frames']:
            last=record['frames'][-1]
            verify(t>last['t'] and step>last['step'],'non-increasing frame time or step')
        names=list(schema)
        planes=[]
        with raw.open('rb') as reader:
            for var in fields:
                q=array.array('f')
                base=nx*ny*nz*names.index(var)
                if ny==1:
                    reader.seek(4*base)
                    q.fromfile(reader,nx*nz)
                else:
                    for k in range(nz):
                        reader.seek(4*(base+(k*ny+j)*nx))
                        q.fromfile(reader,nx)
                if sys.byteorder!='little':
                    q.byteswap()
                planes.append(q)
        a,u,v,w,p,mask=planes[:6]
        verify(all(x in (0.,1.) for x in mask),'invalid active-cell mask')
        verify(any(mask),'entire slice is solid')
        ranges=record['ranges']
        for i in range(nx*nz):
            if not mask[i]:
                continue
            verify(-1.e-6<=a[i]<=1.+1.e-6,'unbounded or nonfinite volume fraction')
            vals=(p[i], math.sqrt(u[i]*u[i]+v[i]*v[i]+w[i]*w[i]), u[i], w[i], v[i])
            if len(planes)>6:
                vals+=planes[6][i],planes[7][i]
            for m,x in enumerate(vals,1):
                if not math.isfinite(x):
                    raise ValueError('nonfinite field')
                if x<ranges[m][0]:
                    ranges[m][0]=x
                if x>ranges[m][1]:
                    ranges[m][1]=x
        if sys.byteorder!='little':
            for q in planes:
                q.byteswap()
        data=zlib.compress(b''.join(q.tobytes() for q in planes),6)
        record['frames'].append(dict(t=t,step=step,data=base64.b64encode(data).decode('ascii')))
    # Place zero at the neutral color for signed velocity components.
    for bounds in record['ranges'][3:6]:
        peak=max(abs(v) for v in bounds)
        bounds[:]=[-peak,peak]
    record['series']=histories(folder,record)
    return record


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path,nargs='+',help='completed run folders with matching fields and axes')
    parser.add_argument('--out',type=Path,required=True,help='new HTML file')
    parser.add_argument('--y-index',type=int,help='zero-based j in each 3D volume, default middle')
    parser.add_argument('--stride',type=int,default=1,help='pack every nth frame and always the last')
    parser.add_argument('--label',action='append',help='optional variant title, once per run in input order')
    args=parser.parse_args()
    if args.stride<1 or args.out.suffix.lower()!='.html' or args.out.exists():
        parser.error('choose a new .html file and positive stride')
    if args.label is not None:
        if len(args.label)!=len(args.folder):
            parser.error('supply one --label per run')
        if any(not s.isprintable() or not s.strip() or len(s)>80 for s in args.label):
            parser.error('use 1 to 80 printable characters for each label')
    try:
        records=[pack(folder,args.y_index,args.stride) for folder in args.folder]
    except (OSError, EOFError, ValueError, KeyError, TypeError, IndexError, OverflowError, csv.Error) as error:
        parser.error(f'cannot pack SOLAR data ({error})')
    for record,label in zip(records,args.label or ()):
        record['label']=label.strip()
    body=json.dumps(records,separators=(',',':'),allow_nan=False).replace('<',r'\u003c').replace('>',r'\u003e')
    template=Path(__file__).with_name('fields.html').read_text()
    args.out.parent.mkdir(parents=True,exist_ok=True)
    with args.out.open('x',encoding='utf-8') as f:
        f.write(template.replace('__SOLAR_DATA__',body))
    print(args.out, len(records), 'runs,',sum(len(r['frames']) for r in records),'snapshots')


if __name__=='__main__':
    main()
