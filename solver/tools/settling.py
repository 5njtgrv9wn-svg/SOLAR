#!/usr/bin/env python3
"""A single aqueous drop in silicone oil. See docs/research/17-settling.md."""
import argparse
import array
import bisect
import csv
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import subprocess
import sys

if __package__:
    from .memory import read_grid
    from .provenance import SOLAR, checked_run, full_history
    from .snapshots import FIELDS, check, frame_info
else:
    from memory import read_grid
    from provenance import SOLAR, checked_run, full_history
    from snapshots import FIELDS, check, frame_info

ROOT = Path(__file__).resolve().parents[2]
VARIANTS = ('base', 'fine', 'half', 'wide', 'long')


def experiment():
    with (ROOT/'data/settling.csv').open() as f:
        reference, = csv.DictReader(line for line in f if not line.startswith('#'))
    return .5*float(reference['diameter_m']), float(reference['velocity_m_s'])


def spec(tag):
    check(tag in VARIANTS, f'unrecognized run {tag}')
    case = json.loads((ROOT/'cases/settling.json').read_text())
    fine, long = tag == 'fine', tag == 'long'
    if long:
        case['t_end'] = 10.
        case['initial']['shapes'][0]['center'][2] = .450
    if tag == 'half':
        case['capillary_factor'] = .25
    nx, nz = (160,640) if fine else (128,1024 if long else 512)
    h = .000332 if fine else .000415
    radius = .170/math.sqrt(math.pi) if tag == 'wide' else .085
    growth = 1.056 if fine else 1.07
    lower, upper = (.14,.47) if long else (.215,.345)
    flags = ['--size',str(radius),'0.5','--cells',str(nx),str(nz),'--blocks','2','4',
             '--side','xmin=AXIS','--side','xmax=WALL','--side','zmin=WALL','--side','zmax=SLIP_WALL',
             '--fine',f'x=0:0.0166:{h}','--fine',f'z={lower}:{upper}:{h}','--growth',str(growth)]
    return case, (nx,1,nz), h, (lower,upper), flags


def solve(batch, tag):
    case, _, _, _, flags = spec(tag)
    base = batch/'grids'/tag
    grid = base/'settling/coarse'
    source = batch/(tag+'.json')
    source.write_text(json.dumps(case,indent=2)+'\n')
    subprocess.run([ROOT/'mesh/bin/box','settling','coarse',base,*flags],check=True)
    subprocess.run([ROOT/'mesh/bin/check',grid], check=True)
    subprocess.run([*SOLAR, '--device','cpu','--precision','double','--checkpoint','--case',source,
                    '--grid',grid,'--out',batch/tag],check=True)


def study_grid(grid, shape, flags):
    """Check the generated 2 by 4 mesh, including the boundary map used by the solver."""
    meta = json.loads((grid/'grid.json').read_text())
    check(meta['command'].split()==['box','settling','coarse',*flags],'grid recipe differs from the study')
    axes = {}
    dims, blocks, _ = read_grid(grid,lines=axes)
    nr, nz = shape[0]//2, shape[2]//4
    check(dims==shape and blocks==[(nr,1,nz)]*8,'unexpected mesh decomposition')
    # Neutral map faces 1/2 span r,y, 3/4 span y,z and 5/6 span z,r.
    # box numbers the two radial blocks first, then advances in z.
    def face(block, side):
        a,b = ((nr+1,2),(2,nz+1),(nz+1,nr+1))[(side-1)//2]
        return f'{block} {side} 1 {a} 1 {b}'

    header = ['8']
    patches, joins = [], []
    for b in range(1,9):
        header.append(f'{b} {nr+1} 2 {nz+1}')
        patches.extend([('front','Symmetry-Y '+face(b,5)), ('back','Symmetry-Y '+face(b,6))])
        if b%2:
            patches.append(('left','AXIS '+face(b,3)))
            joins.append(f'ONE_TO_ONE {face(b,4)} {face(b+1,3)} FALSE')
        else:
            patches.append(('right','WALL '+face(b,4)))
        if b<=2:
            patches.append(('bottom','WALL '+face(b,1)))
        if b>6:
            patches.append(('top','SLIP_WALL '+face(b,2)))
        else:
            joins.append(f'ONE_TO_ONE {face(b,2)} {face(b+2,1)} FALSE')

    lines = [' '.join(row.partition('#')[0].split()) for row in (grid/'grid.nmf').read_text().splitlines()]
    records = [row for row in lines if row]
    check(records[:9]==header,'unexpected grid.nmf block header')
    boundaries = [row for row in records[9:] if not row.startswith('ONE_TO_ONE ')]
    connections = [row for row in records[9:] if row.startswith('ONE_TO_ONE ')]
    check(len(boundaries)==len(meta['names']) and all(isinstance(n,str) for n in meta['names'])
          and sorted(zip(meta['names'],boundaries))==sorted(patches),
          'grid.nmf boundary conditions differ from the study')
    check(sorted(connections)==sorted(joins),'grid.nmf joins differ from the study')
    return axes


def slope(times, values, begin, end):
    ids = range(bisect.bisect_left(times,begin-1e-12),bisect.bisect_right(times,end+1e-12))
    check(len(ids)>2, 'insufficient samples in fit window')
    mt = math.fsum(times[i] for i in ids)/len(ids)
    mz = math.fsum(values[i] for i in ids)/len(ids)
    return math.fsum((values[i]-mz)*(times[i]-mt) for i in ids)/math.fsum((times[i]-mt)**2 for i in ids)


def station_slope(times, travelled, lower=.24, upper=.26):
    """Fit with interpolated samples at the two physical station boundaries."""
    check(times and len(times)==len(travelled) and travelled[0]<lower<upper<=travelled[-1],
          'trajectory does not span the sampling interval')
    start = next(i for i,x in enumerate(travelled) if x>=lower)
    stop = next(i for i,x in enumerate(travelled) if x>=upper)
    check(all(travelled[i]>travelled[i-1] for i in range(start,len(times))),
          'non-monotone late trajectory')

    def crossing(i, x):
        f=(x-travelled[i-1])/(travelled[i]-travelled[i-1])
        return times[i-1]+f*(times[i]-times[i-1])

    t0,t1 = crossing(start, lower),crossing(stop, upper)
    # Count a sample exactly on either boundary just once.
    inside = start + int(travelled[start]==lower)
    return slope([t0, *times[inside:stop], t1],
                 [lower, *travelled[inside:stop], upper],t0,t1)


def station_result(tag, times, travelled, ref):
    if tag!='long':
        return None, 'not_required'
    if travelled[-1]<.26:
        return None, 'insufficient_travel'
    speed = station_slope(times, travelled)
    return speed, 'pass' if abs(speed/ref-1)<=.08 else 'outside_tolerance'


def largest_ratio(lines):
    sizes = [b-a for a,b in zip(lines,lines[1:])]
    return max(max(a/b,b/a) for a,b in zip(sizes,sizes[1:]))


def phase_statistics(rows, start):
    """Mean, extrema and RMS deviation of linearly interpolated downward speed."""
    end = float(rows[-1]['time'])
    check(float(rows[0]['time'])<=start<end, 'invalid velocity window')
    segments = []
    integral = 0
    for a,b in zip(rows,rows[1:]):
        t0,t1 = float(a['time']),float(b['time'])
        if t1<=start:
            continue
        q0,q1 = -float(a['rise_speed']),-float(b['rise_speed'])
        dt = t1-max(t0,start)
        integral += dt*(q1+.5*(q0-q1)*dt/(t1-t0))
        if t0<start:
            q0 = q1+(q0-q1)*dt/(t1-t0)
        segments.append((dt,q0,q1))
    avg = integral/(end-start)
    lo = min(min(a,b) for _,a,b in segments)
    hi = max(max(a,b) for _,a,b in segments)
    # Integrate the square of the interpolant about its mean on each interval.
    variance = math.fsum(dt*((a-avg)**2+(a-avg)*(b-avg)+(b-avg)**2)/3
                         for dt,a,b in segments)/(end-start)
    return avg,lo,hi,math.sqrt(variance)


def mean_velocity(rows, start):
    return phase_statistics(rows,start)[0]


def extents(centres, values):
    # Each connected segment at half height has a crossing at each interior end.
    hits = []
    for x,y,a,b in zip(centres,centres[1:],values,values[1:]):
        if (a>=.5)!=(b>=.5):
            hits.append(x+(y-x)*(.5-a)/(b-a))
    return hits


def morphology(raw, lines):
    r,z = [[(a+b)*.5 for a,b in zip(lines[d],lines[d][1:])] for d in 'xz']
    nx, nz = len(r),len(z)
    a = array.array('f')
    with raw.open('rb') as stream:
        a.fromfile(stream,nx*nz)
    if sys.byteorder!='little':
        a.byteswap()
    check(all(-1e-6<=x<=1+1e-6 for x in a), 'invalid saved phase field')
    remaining = {i for i,f in enumerate(a) if f>=.5}
    check(remaining,'no resolved drop')
    count = 0
    while remaining:
        count+=1
        queue = [remaining.pop()]
        while queue:
            n = queue.pop()
            for j in (n-nx,n+nx,n+1 if n%nx<nx-1 else -1,n-1 if n%nx else -1):
                if j in remaining:
                    remaining.remove(j)
                    queue.append(j)
    radial, vertical = [], []
    for k in range(nz):
        row = a[k*nx:(k+1)*nx]
        if max(row)>=.5:
            check(row[-1]<.5,'drop reached side wall')
            radial.extend(extents(r,row))
    for i in range(nx):
        col = a[i::nx]
        if max(col)>=.5:
            check(col[0]<.5 and col[-1]<.5,'drop reached lid or floor')
            vertical.extend(extents(z,col))
    check(radial and vertical, 'missing half-fraction interface')
    return (max(vertical)-min(vertical))/(2*max(radial)), count, max(radial), min(vertical), max(vertical)


def evaluate(batch, tag):
    folder = batch/tag
    case, shape, h, (lower,upper), flags = spec(tag)
    grid = batch/'grids'/tag/'settling/coarse'
    axes = study_grid(grid, shape, flags)
    s = checked_run(folder,case,device='cpu',level='coarse',blocks=8,shape=shape,
                    spacing=h,stretched_lines=axes)
    check(abs(s['h_min']/h-1)<1e-8 and s['closed'],'unexpected spacing or open domain')
    R, ref = experiment()
    sphere = case['initial']['shapes'][0]
    check(R==sphere['radius'], 'wrong drop diameter')
    end, period = case['t_end'], case['output']['every']
    # Match the driver's capillary time limit, including in the half-step variant.
    density_sum = sum(f['rho'] for f in s['fluids'])
    dt_cap = case['capillary_factor']*math.sqrt(density_sum*s['h_min']**3/(4*math.pi*s['sigma']))
    rows = full_history(folder,s,dt_max=dt_cap)
    times = [float(r['time']) for r in rows]
    z_initial = float(rows[0]['centroid_z'])
    travelled = [z_initial-float(r['centroid_z']) for r in rows]
    late = slope(times,travelled,end-.8,end)
    split = abs(slope(times,travelled,end-.8,end-.4)-slope(times,travelled,end-.4,end))/ref
    avg, phase_min, phase_max, phase_rms = phase_statistics(rows,end-.8)
    check(s['frames']==1+round(end/period),'missing snapshots')
    ratios = []
    pieces = 0
    inner = True
    for f in range(s['frames']):
        raw,t,step = frame_info(folder,s,f,FIELDS['lowspeed'])
        check(abs(t-f*period)<1e-10 and abs(t-times[step])<1e-10,'unexpected snapshot time')
        aspect,n,r,z0,z1 = morphology(raw,axes)
        pieces = max(pieces,n)
        inner &= r<.0166 and z0>lower and z1<upper
        if t>=end-.8-1e-10:
            ratios.append(aspect)
    cross_speed, station = station_result(tag,times,travelled,ref)
    initial = abs(s['initial_volume1']/(4*math.pi*R**3/3)-1)
    drift = s['max_abs_balance1']/s['initial_volume1']
    div = max(float(r['dt'])*float(r['max_divergence']) for r in rows)
    passed = (abs(late/ref-1)<=.08 and split<=.01 and abs(late-avg)/ref<=.01 and inner and
              station in ('not_required','pass') and
              min(ratios)>=.90 and max(ratios)<=1.10 and pieces==1 and div<1e-3 and max(initial,drift)<1e-6
              and s['alpha_min']>=-1e-6 and s['alpha_max']<=1+1e-6 and not s['warnings']
              and s['pressure_misses']==s['viscous_misses']==0)
    result = dict(variant=tag, radial=shape[0], axial=shape[2],
                  max_adjacent_ratio=max(largest_ratio(axes[d]) for d in 'xz'),
                  step_count=s['steps'], end_s=end,
                  distance_m=travelled[-1], speed_m_s=late, signed_error=(late/ref-1), phase_mean_m_s=avg,
                  split_change_rel=split, station_speed_m_s=cross_speed, min_aspect=min(ratios),
                  max_aspect=max(ratios), max_components=pieces, inside_band=inner, initial_volume_error=initial,
                  peak_volume_drift=drift, max_dt_div=div, peak_divergence=s['peak_divergence'],
                  pressure_misses=s['pressure_misses'],viscous_misses=s['viscous_misses'],passed=passed,
                  phase_min_m_s=phase_min, phase_max_m_s=phase_max, phase_rms_deviation_m_s=phase_rms,
                  max_dt_s=max(float(r['dt']) for r in rows),station_status=station)
    station_note = ''
    if station=='insufficient_travel':
        station_note = f'  station interval incomplete ({1000*travelled[-1]:.3f} of 260 mm)'
    elif cross_speed is not None:
        station_note = f'  station {1000*cross_speed:.5f} mm/s ({station.replace("_"," ")})'
    print(tag, f'{1000*late:.5f} mm/s  error {100*(late/ref-1):+.3f}%  split {100*split:.4f}%  '
          f'phase RMS deviation {1000*phase_rms:.5f} mm/s  aspect {min(ratios):.4f} to {max(ratios):.4f}'
          f'{station_note}', 'PASS' if passed else 'FAIL', flush=True)
    return result


def write(path, records):
    with path.open('x',newline='') as stream:
        writer = csv.DictWriter(stream,fieldnames=list(records[0]),lineterminator='\n')
        writer.writeheader()
        for r in records:
            writer.writerow({k:format(v,'.11g') if isinstance(v,float) else v for k,v in r.items()})


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    target = ap.add_mutually_exclusive_group()
    target.add_argument('--out',type=Path,help='new directory')
    target.add_argument('--read',type=Path,help='rescore a saved batch')
    target.add_argument('--extend',type=Path,help='add new variants to a previous batch')
    ap.add_argument('--variants',nargs='+',choices=VARIANTS,help='only run these checks')
    ap.add_argument('--results',type=Path,help='new directory for CSVs')
    a = ap.parse_args()
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    batch = (a.read or a.extend or a.out or ROOT/'runs/settling'/stamp).resolve()
    if not a.read and not a.extend:
        batch.mkdir(parents=True)
    check(batch.is_dir(),'batch folder is missing')
    print('Batch',batch,flush=True)
    selected = list(dict.fromkeys(a.variants or VARIANTS))
    records = {}
    for tag in selected:
        if not a.read and not (a.extend and (batch/tag).exists()):
            solve(batch,tag)
        records[tag] = evaluate(batch,tag)
    out = a.results or (batch/('review_'+stamp) if a.read or a.extend else batch)
    if out!=batch:
        out.mkdir(parents=True)
    write(out/'settling.csv',list(records.values()))
    comparisons = []
    _, ref = experiment()
    for tag,limit in [('fine',.03),('half',.01),('wide',.02),('long',.02)]:
        if 'base' in records and tag in records:
            delta = abs(records[tag]['speed_m_s']-records['base']['speed_m_s'])/ref
            comparisons.append(dict(variant=tag,change_rel=delta,limit=limit,passed=delta<=limit))
    if comparisons:
        write(out/'settling_checks.csv',comparisons)
    if len(selected)!=len(VARIANTS):
        print('Partial study. Remaining sensitivities have not been assessed.')
    print('Results',out,flush=True)
    return int(not all(v['passed'] for v in list(records.values())+comparisons))


if __name__=='__main__':
    try:
        sys.exit(main())
    except (OSError, KeyError, ValueError, EOFError, subprocess.CalledProcessError) as e:
        sys.exit(f'Settling comparison failed: {e}')
