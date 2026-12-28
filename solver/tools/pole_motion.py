#!/usr/bin/env python3
"""Compare axial feature tracking with the local gas velocity and projected gas edge."""
from array import array
import argparse
from bisect import bisect_right
import json
from pathlib import Path
import sys

if __package__:
    from . import shock_sphere as sphere
    from .snapshots import FIELDS, frame_info, check
else:
    import shock_sphere as sphere
    from snapshots import FIELDS, frame_info, check

tracker = sphere.tracker


def axial_sample(x, velocity, pressure, rho, where):
    """Linear interpolation of −u and of cellwise (∂p/∂x)/ρ at a resolved interface."""
    i = bisect_right(x, where)
    check(2 <= i < len(x)-1, 'crossing too close to boundary for a pressure gradient')
    w = (where-x[i-1])/(x[i]-x[i-1])
    def acceleration(j):
        check(rho[j] > 0, 'nonpositive density')
        return (pressure[j+1]-pressure[j-1])/(x[j+1]-x[j-1])/rho[j]
    return (-(velocity[i-1]*(1-w)+velocity[i]*w),
            acceleration(i-1)*(1-w)+acceleration(i)*w)


def edge(x, rows, level):
    """Use only transverse rows with one resolved interval, including the axis."""
    positions = [tracker.interfaces(x,a,level)[1] for a in rows]
    check(positions and positions[0] is not None, 'unresolved interface on the axis')
    resolved = [(v,k) for k,v in enumerate(positions) if v is not None]
    value, k = max(resolved,key=lambda item:item[0])
    return positions[0], value, k, len(resolved)


def secant(times, positions, k):
    """Leftward positive, centered about a saved frame using the t ± 4 µs samples."""
    check(2 <= k < len(times)-2 and len(times)==len(positions), 'bad track length')
    a,b=k-2,k+2
    check(positions[a] is not None and positions[b] is not None and
          max(abs(times[k]-times[a]-4e-6),abs(times[b]-times[k]-4e-6))<1e-14,
          'missing crossing or inconsistent local spacing')
    return (positions[a]-positions[b])/(times[b]-times[a])


def measure(base, tag, level, device):
    info, _, _ = sphere.assess(base,tag,level,device)
    folder=base/tag
    s=json.loads((folder/'status.json').read_text())
    axes=json.loads((folder/'axes.json').read_text())
    nx,ny,nz=s["shape"]
    x=[(u+v)*.5 for u,v in zip(axes['x'], axes['x'][1:])]
    with (folder/'centerline.csv').open() as file:
        tracks=sphere.tracks(x, tracker.centerline(file,nx))
    times=[r[0] for r in tracks]
    fields = FIELDS['compressible']
    records=[]
    for frame in (2,3,4,5):
        raw,t,_=frame_info(folder,s,frame,fields)
        tick=15*frame
        check(abs(times[tick]-t)<1e-14,'field and trajectory clocks differ')
        with raw.open('rb') as stream:
            def line(name, k=0):
                stream.seek(4*(list(fields).index(name)*s["cells"]+k*nx*ny))
                row=array("f")
                row.fromfile(stream,nx)
                if sys.byteorder!="little":
                    row.byteswap()
                return row
            alpha=[line("alpha1",k) for k in range(nz)]
            u,p,rho=(line(name) for name in ("u","p","rho"))
        for m, threshold in enumerate(tracker.LEVELS):
            track = [r[3][m] for r in tracks]
            if track[tick] is None:
                continue
            position,extent,k,count=edge(x,alpha,sphere.CORE*threshold)
            check(abs(position-track[tick])<1e-8,'snapshot disagrees with centerline')
            speed,accel=axial_sample(x,u,p,rho,position)
            dt=t*1e6-info["impact_us"]
            fit=secant(times,track,tick)
            records.append(dict(series=tag,device=device,cells=s['cells'],time_us=t*1e6,
                                since_impact_us=dt,in_window=8<=dt<=70,relative_level=threshold,
                                x_axis_mm=1000*position,x_projected_mm=1000*extent,
                                excess_mm=1000*(extent-position),outermost_k=k,resolved_rows=count,
                                gas_m_s=speed,secant_m_s=fit,gas_minus_secant_m_s=speed-fit,
                                dp_dx_over_rho_m_s_per_us=accel*1e-6))
    check(sum(r['in_window'] for r in records)==6,'missing early samples')
    return records


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--read',required=True,type=Path,help='complete shock_sphere batch')
    p.add_argument('--out',required=True,type=Path,help='new diagnostic CSV')
    a=p.parse_args()
    check(not a.out.exists(),f'refusing to replace {a.out}')
    rows=[]
    for spec in sphere.design((a.read/'metal').exists()):
        rows.extend(measure(a.read,*spec))
    sphere.write(a.out,rows)
    print(a.out,len(rows),'velocity and projection samples')


if __name__=='__main__':
    try:
        main()
    except (ValueError,KeyError,TypeError,OSError,EOFError) as e:
        sys.exit(f'Pole and interface comparison failed: {e}')
