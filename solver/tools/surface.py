#!/usr/bin/env python3
"""Pack uniform, full 3D SOLAR boxes for an offline WebGL 2 interface viewer."""
import argparse
from array import array
import base64
import json
import math
from pathlib import Path
import sys
import zlib

if __package__:
    from .snapshots import FIELDS, check, coordinates, frame_info, read_json
else:
    from snapshots import FIELDS, check, coordinates, frame_info, read_json

ROOT = Path(__file__).resolve().parents[2]


def bounds(a, shape):
    """Crop the ray search, with halo for trilinear interpolation and normals."""
    nx,ny,nz = shape
    lo,hi = list(shape), [-1]*3
    for start in range(0,len(a),nx):
        row = a[start:start+nx]
        if max(row) < .05:
            continue
        k,j = divmod(start//nx,ny)
        i = next(i for i,q in enumerate(row) if q>=.05)
        r = nx-1-next(i for i,q in enumerate(reversed(row)) if q>=.05)
        lo = list(map(min,lo,(i,j,k)))
        hi = list(map(max,hi,(r,j,k)))
    if hi[0] < 0:
        return [[0]*3,[1]*3]
    return [[max(0,(v-2)/n) for v,n in zip(lo,shape)],
            [min(1,(v+3)/n) for v,n in zip(hi,shape)]]


def channel(v,low,high):
    """Linear 8-bit transfer of a finite field with a constant-value case."""
    if low==high:
        return bytes(len(v))
    scale=255/(high-low)
    return bytes(int((x-low)*scale+.5) for x in v)


def pack_frame(raw,shape):
    count=math.prod(shape)
    with raw.open('rb') as f:
        def load(name):
            q=array('f')
            q.fromfile(f,count)
            if sys.byteorder!='little':
                q.byteswap()
            check(all(map(math.isfinite,q)),f'{raw}: nonfinite {name}')
            return q
        a=load('alpha1')
        check(min(a)>=-1e-6 and max(a)<=1+1e-6, f'{raw}: unbounded fraction')
        b=load('alpha2')
        check(all(abs(x+y-1)<=1e-6 for x,y in zip(a,b)),f'{raw}: inconsistent fractions')
        del b
        speed=array('d',(math.hypot(*v) for v in zip(load('u'),load('v'),load('w'))))
        p=load('pressure')
        mask=load('active')
        check(min(mask)==max(mask)==1,f'{raw}: use the slice viewer for a masked domain')
    vmax,pmin,pmax=max(speed),min(p),max(p)
    raw_rgb=bytearray(3*count)
    raw_rgb[0::3]=channel(a,0,1)
    raw_rgb[1::3]=channel(speed,0,vmax)
    raw_rgb[2::3]=channel(p,pmin,pmax)
    return dict(crop=bounds(a,shape),fraction=[min(a),max(a)],speed=vmax,pressure=[pmin,pmax],
                data=base64.b64encode(zlib.compress(raw_rgb,5)).decode('ascii'))


def pack(folder,stride=1):
    s=read_json(folder/'status.json')
    check(s['status']=='complete' and s['mode'] in FIELDS, f'{folder}: need a complete SOLAR run')
    axes=coordinates(folder,s,collapse=False)
    nx,ny,nz=s['shape']
    check(min(nx,ny,nz)>1 and not s.get('axisymmetric'), 'use the slice viewer for 1D or 2D data')
    check(nx*ny*nz==s['cells'],'use the slice viewer for masked data')
    check(stride>0,'stride must be positive')
    span=[line[-1]-line[0] for line in axes]
    for line,d,n in zip(axes,span,s['shape']):
        check(math.isfinite(d) and all(abs((b-a)/(d/n)-1)<1e-8 for a,b in zip(line,line[1:])),
              'use the slice viewer for a stretched box')
    # Reflect only the bundled quarter-sphere case, never infer a symmetry
    # plane just from a box origin or the fluid name.
    mirror=(s['name']=='shock_sphere' and s['mode']=='compressible' and axes[1][0]==axes[2][0]==0
            and read_json(folder/'case.json')==read_json(ROOT/'cases/shock_sphere.json'))
    frames=[]
    for i in sorted(set(range(0,s['frames'],stride))|{s['frames']-1}):
        raw,t,step=frame_info(folder,s,i,FIELDS[s['mode']])
        check((not frames and t==0 and step==0) or (frames and t>frames[-1]['t'] and step>frames[-1]['step']),
              'unexpected first frame or non-increasing time')
        frames.append(dict(index=i,t=t,step=step,**pack_frame(raw,s['shape'])))
    return dict(name=s['name'],mode=s['mode'],shape=s['shape'],blocks=s['blocks'],
                device=s['device'],precision=s['precision'],fluids=[f['id'] for f in s['fluids']],
                mirror=mirror,origin=[a[0] for a in axes],span=span,frames=frames,
                speed=max(f['speed'] for f in frames),
                pressure=[min(f['pressure'][0] for f in frames),max(f['pressure'][1] for f in frames)])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',nargs='+',type=Path,help='completed, uniform 3D run directories')
    p.add_argument('--out',type=Path,required=True,help='new offline HTML file')
    p.add_argument('--stride',type=int,default=1,help='pack every Nth field and always the last')
    a=p.parse_args()
    if a.out.exists() or a.out.suffix.lower()!='.html' or a.stride<1:
        p.error('choose a new .html file and positive stride')
    try:
        records=[pack(f,a.stride) for f in a.folder]
        data=json.dumps(records,allow_nan=False,separators=(',',':')).replace('<',r'\u003c').replace('>',r'\u003e')
        template=Path(__file__).with_name('surface.html').read_text()
        a.out.parent.mkdir(parents=True,exist_ok=True)
        with a.out.open('x',encoding='utf8') as f:
            f.write(template.replace('__SOLAR_VOLUMES__',data))
        print(a.out, len(records), 'runs,',sum(len(r['frames']) for r in records),'volumes')
    except (OSError,EOFError,ValueError,KeyError,TypeError,IndexError,OverflowError) as error:
        p.error(f'cannot pack SOLAR volume ({error})')


if __name__=='__main__':
    main()
