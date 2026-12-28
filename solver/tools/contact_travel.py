#!/usr/bin/env python3
"""Compare a moving water–air contact with a sharp step and its exact cell averages."""
import argparse
from array import array
import csv
import json
import math
from pathlib import Path
import struct
import subprocess
import sys

if __package__:
    from .memory import read_grid
    from .provenance import ROOT, SOLAR, checked_run
    from .snapshots import FIELDS, check, frame_info
else:
    from memory import read_grid
    from provenance import ROOT, SOLAR, checked_run
    from snapshots import FIELDS, check, frame_info


SIZES = (100,200,400,800,1600)
INTERVAL, LAST = .00025, 40
END = LAST*INTERVAL
U, P = 10., 101325.
WATER, AIR = 1000., 1.204
GW, GA, PINF = 6.12, 1.4, 343.e6
EW = (P+GW*PINF)/(GW-1)+.5*WATER*U**2
EA = P/(GA-1)+.5*AIR*U**2
STATES = dict(mass1=(WATER,0.), mass2=(0.,AIR), momentum_x=(WATER*U,AIR*U), energy=(EW,EA))
TRANSVERSE = ('momentum_y','momentum_z')
COUNTS = ('first_order_steps','retries','repair_patches')


def specification(order):
    """Pin the physical states independently of the launcher and the archived case."""
    case = json.loads((ROOT/'cases/contact.json').read_text())
    def state(a):
        return dict(alpha1=a,m1=WATER*a,m2=AIR*(1-a),velocity=[U,0,0],pressure=P)
    face = dict(type='halfspace',point=[.5,0,0],normal=[1,0,0])
    expected = dict(name='contact',mode='compressible',grid='tube',order=2,fluids=['water','air'],
                    eos=dict(water=dict(gamma=GW,p_inf=PINF),air=dict(gamma=GA,p_inf=0)),
                    initial=dict(background=state(0),regions=[dict(shape=face,state=state(1))]),
                    t_end=INTERVAL,cfl=.4,output=dict(every=INTERVAL/4,history_every=10,probes=[]))
    check(case==expected and order in (1,2),'contact case differs from the reference')
    case.update(name='contact_travel',order=order,t_end=END,
                output=dict(every=INTERVAL,history_every=1,probes=[]))
    return case


def flags(n):
    return ['--size','1',str(1/n),'--cells',str(n),'1','--blocks','2','1','--any-count',
            '--side','xmin=OPEN','--side','xmax=OUTFLOW']


def grid_axes(grid,n):
    meta = json.loads((grid/'grid.json').read_text())
    axes = {}
    shape,blocks,count = read_grid(grid,lines=axes)
    check(n%2==0 and shape==(n,1,1) and blocks==[(n//2,1,1)]*2 and count==10
          and meta['command'].split()==['box','tube','coarse',*flags(n)]
          and (meta['geometry'],meta['level'],meta['kind'])==('tube','coarse','uniform'),
          f'{grid}: wrong tube geometry or recipe')
    m = n//2+1
    expected = ['2',f'1 {m} 2 2',f'2 {m} 2 2']
    for b,end in ((1,'OPEN 1 3'),(2,'OUTFLOW 2 4')):
        expected.append(end+' 1 2 1 2')
        expected.extend(f'Symmetry-Y {b} {face} 1 2 1 {m}' for face in (5,6))
        expected.extend(f'WALL {b} {face} 1 {m} 1 2' for face in (1,2))
    expected.append('ONE_TO_ONE 1 4 1 2 1 2 2 3 1 2 1 2 FALSE')
    rows = [' '.join(r.partition('#')[0].split()) for r in (grid/'grid.nmf').read_text().splitlines()]
    check([r for r in rows if r]==expected,f'{grid}: unexpected boundary or block join')
    # Verify block placement as well as the union of all grid lines.
    with (grid/'grid.x').open('rb') as stream:
        stream.seek(4+2*12)
        for block in range(2):
            start = block*(n//2)
            for axis in 'xyz':
                coords = struct.unpack(f'<{4*m}d',stream.read(4*m*8))
                line = axes[axis]
                for j in range(4):
                    row = line[start:start+m] if axis=='x' else [line[j%2 if axis=='y' else j//2]]*m
                    check(list(coords[j*m:(j+1)*m])==row,f'{grid}: wrong {axis} block coordinates')
    check(axes['x'][n//2]==.5,f'{grid}: join must coincide with the initial contact')
    return axes


def solve(path,n,order):
    path.mkdir()
    source = path/'input.json'
    source.write_text(json.dumps(specification(order),indent=2)+'\n')
    grid = path/'grids/tube/coarse'
    with (path/'log').open('x') as log:
        subprocess.run([ROOT/'mesh/bin/box','tube','coarse',path/'grids',*flags(n)],stdout=log,check=True)
        subprocess.run([ROOT/'mesh/bin/check',grid],stdout=log,check=True)
        result = subprocess.run([*SOLAR,'--case',source,'--grid',grid,'--out',path/'run',
                                 '--device','cpu','--precision','double'],stdout=log,stderr=subprocess.STDOUT)
    if result.returncode:
        (path/'failure.json').write_text(json.dumps(dict(n=n,order=order,exit_code=result.returncode))+'\n')


def reference(n,k):
    """At 250 μs intervals the exact contact position is (200 + k)/400 metres."""
    i,r = divmod((200+k)*n,400)
    theta = r/400
    return (200+k)/400,theta,[1.]*i+[theta]+[0.]*(n-i-1)


def norms(q,c,left,right,scale):
    n = len(q)
    check(len(c)==n and n>0 and scale>0,'inconsistent profile or normalization')
    avg = math.fsum(abs(v-(a*left+(1-a)*right)) for v,a in zip(q,c))
    sharp = math.fsum(a*abs(v-left)+(1-a)*abs(v-right) for v,a in zip(q,c))
    projection = 2*abs(left-right)*math.fsum(a*(1-a) for a in c)
    return tuple(value/(n*scale) for value in (avg,sharp,projection))


def crossing(c,level):
    """Return a single descending crossing between consecutive centres."""
    cuts = [i for i in range(1,len(c)) if (c[i-1]<level)!=(c[i]<level)]
    if len(cuts)!=1 or c[0]<level:
        return None
    i, = cuts
    return (i-.5+(c[i-1]-level)/(c[i-1]-c[i]))/len(c)


def errors(alpha,rho,p,u,k):
    n = len(alpha)
    x,theta,c = reference(n,k)
    target = x*WATER+(1-x)*AIR
    integral = math.fsum(rho)/n
    d,ds,dp = norms(rho,c,WATER,AIR,target)
    a,sa,pa = norms(alpha,c,1.,0.,1.)
    left,mid,right = (crossing(alpha,level) for level in (.9,.5,.1))
    resolved = None not in (left,mid,right) and left<mid<right
    return dict(time_s=k*INTERVAL,travel_m=k/400,travel_cells=n*k/400,cut_fraction=theta,
                exact_x_m=x,projected_x50_m=crossing(c,.5),contact_m=mid,
                contact_error_cells=abs(mid-x)*n if mid is not None else None,
                width_m=right-left if resolved else None,width_cells=(right-left)*n if resolved else None,
                alpha_integral_m=math.fsum(alpha)/n,density_integral_kg_m2=integral,
                signed_density_error=integral/target-1,
                L1_rho=d,L1_rho_sharp=ds,L1_rho_projection=dp,
                L1_alpha=a,L1_alpha_sharp=sa,L1_alpha_projection=pa,
                Linf_p=max(abs(v-P) for v in p)/P,Linf_u=max(abs(v-U) for v in u)/U)


def upwind_subcell(n,k,log_dry):
    """First receiving cell after scalar upwinding with the observed step sizes."""
    d = n*k/400
    if d>1:
        return None
    return 2*max(0.,d+math.expm1(log_dry))/n


def analytical(n):
    area = (1/n)**2
    return {key:(area*.5*(l+r),area*U*(l-r)) for key,(l,r) in STATES.items()}


def history(stream,status,n):
    """Reconstruct every budget, retaining just the rows tied to field output."""
    expected = analytical(n)
    keys = (*STATES,*TRANSVERSE)
    peaks = dict.fromkeys(keys,0.)
    prev = None
    samples = []
    cfl = analytic = transfer = transverse = log_dry = 0.
    for i,line in enumerate(csv.DictReader(stream)):
        row = {k:float(v) for k,v in line.items()}
        t,dt = row['time'],row['dt']
        check(all(map(math.isfinite,row.values())) and row['step']==i
              and status['alpha_min']<=row['alpha_min']<=row['alpha_max']<=status['alpha_max']
              and all(row[key]>=status[key] for key in ('min_m1','min_m2','min_pressure','min_sound_speed_sq'))
              and 0<=row['cfl']<=status['peak_cfl'] and row['max_speed']>=0,
              f'inconsistent history at step {i}')
        if not i:
            first = row
            check(t==dt==row['cfl']==0 and all(row[k]==0 for k in COUNTS)
                  and all(row['inflow_'+k]==0 for k in keys),'nonzero initial step')
        else:
            check(t>prev['time'] and 0<dt and abs(t-prev['time']-dt)<END*1e-13
                  and 0<U*dt*n<1 and row['cfl']>0 and all(row[k].is_integer() and prev[k]<=row[k] for k in COUNTS)
                  and row['first_order_steps']-prev['first_order_steps']<=1,f'bad step {i}')
            log_dry += math.log1p(-U*dt*n)
        cfl = max(cfl,row['cfl'])
        for key in keys:
            net,err = row['inflow_'+key],row['balance_'+key]
            check(row[key]-first[key]-net==err,f'inconsistent {key} budget at step {i}')
            peaks[key] = max(peaks[key],abs(err))
            if key in TRANSVERSE:
                transverse = max(transverse,abs(row[key]),abs(net),abs(err))
            else:
                initial,rate = expected[key]
                scale = max(abs(initial),abs(END*rate))
                analytic = max(analytic,abs(row[key]-initial-t*rate)/scale)
                transfer = max(transfer,abs(net-t*rate)/scale)
        if len(samples)<=LAST and t==len(samples)*INTERVAL:
            samples.append((row,log_dry))
        prev = row
    check(prev and i==status['steps'] and prev['time']==END and cfl==status['peak_cfl']
          and all(status[k]==prev[k] for k in COUNTS) and len(samples)==LAST+1==status['frames'],
          'incomplete history or different output schedule')
    for k in keys:
        check(status['budgets'][k]==dict(initial=first[k],inflow=prev['inflow_'+k],
                                         balance=prev['balance_'+k],max_abs_balance=peaks[k]),
              f'status and {k} budget differ')
    result = dict(peak_transfer_error=transfer,peak_inventory_error=analytic,transverse=transverse)
    result.update({'balance_'+k:peaks[k]/max(abs(initial),abs(END*rate)) for k,(initial,rate) in expected.items()})
    return result,samples


def binary32(value):
    return struct.unpack('<f',struct.pack('<f',value))[0]


def snapshot(folder,status,k,row):
    fields = FIELDS['compressible']
    n = status['cells']
    raw,t,step = frame_info(folder,status,k,fields)
    check(t==row['time']==k*INTERVAL and step==row['step'],f'{raw}: frame does not match history')
    q = {}
    with raw.open('rb') as stream:
        for key in fields:
            values = array('f')
            values.fromfile(stream,n)
            if sys.byteorder!='little':
                values.byteswap()
            check(all(map(math.isfinite,values)),f'{raw}: nonfinite {key}')
            q[key] = values
    check(all(a==1 for a in q['active']) and not any(q['v']) and not any(q['w'])
          and min(q['rho'])>0 and min(q['p'])>0
          and all(abs(a+b-1)<2e-7 for a,b in zip(q['alpha1'],q['alpha2']))
          and all(abs(a+b-r)<2e-7*r for a,b,r in zip(q['m1'],q['m2'],q['rho'])),
          f'{raw}: invalid field or transverse motion')
    totals = dict(mass1=math.fsum(q['m1']),mass2=math.fsum(q['m2']),energy=math.fsum(q['E']),
                  momentum_x=math.fsum(r*v for r,v in zip(q['rho'],q['u'])))
    check(all(math.isclose(v/n**3,row[key],rel_tol=2e-7) for key,v in totals.items()),
          f'{raw}: snapshot integrals differ from history')
    if k==0:
        for i in range(n):
            a = float(i<n//2)
            target = dict(alpha1=a,alpha2=1-a,m1=a*WATER,m2=(1-a)*AIR,
                          E=EW if a else EA,p=P,u=U,rho=WATER if a else AIR)
            check(all(q[key][i]==binary32(v) for key,v in target.items()),f'{raw}: initial state at cell {i}')
    return q


def final_solution(stream,n,q,last):
    """Recover primitives independently in double and tie the final profiles to both archives."""
    reader = csv.DictReader(stream)
    check(reader.fieldnames=='x m1 m2 momentum energy alpha rho u p'.split(),'wrong solution schema')
    cells = [{key:float(v) for key,v in r.items()} for r in reader]
    check(len(cells)==n,'incorrect solution length')
    alpha,rho,p,u = [],[],[],[]
    for i,r in enumerate(cells):
        check(all(map(math.isfinite,r.values())) and abs(r['x']-(i+.5)/n)<1e-12,
              f'invalid solution row {i}')
        c,m,j = r['alpha'],r['m1']+r['m2'],r['momentum']
        check(m>0 and m==r['rho'] and math.isclose(j/m,r['u'],rel_tol=1e-14),
              f'inconsistent mass or velocity at cell {i}')
        a = c/(GW-1)+(1-c)/(GA-1)
        b = c*(GW/(GW-1))*PINF
        pressure = (r['energy']-.5*j*(j/m)-b)/a
        check(math.isclose(pressure,r['p'],rel_tol=1e-10),f'inconsistent pressure at cell {i}')
        saved = dict(alpha1=c,alpha2=1-c,rho=m,u=r['u'],p=r['p'],m1=r['m1'],m2=r['m2'],E=r['energy'])
        check(all(q[key][i]==binary32(v) for key,v in saved.items()),
              f'final snapshot differs from double solution at cell {i}')
        alpha.append(c)
        rho.append(m)
        p.append(pressure)
        u.append(j/m)
    metrics = errors(alpha,rho,p,u,LAST)
    metrics['Linf_p'] = max(metrics['Linf_p'],max(abs(r['p']-P) for r in cells)/P)
    values = dict(mass1='m1',mass2='m2',momentum_x='momentum',energy='energy')
    for key,(initial,rate) in analytical(n).items():
        total = math.fsum(r[values[key]] for r in cells)/n**3
        scale = max(abs(initial),abs(rate*END))
        check(abs(total-last[key])<1e-12*scale,f'{key}: final double integral differs from history')
        metrics['final_balance_'+key] = abs(total-initial-last['inflow_'+key])/scale
        metrics['final_exact_'+key] = abs(total-initial-END*rate)/scale
    return metrics


def profile_issues(row,tol):
    issues = []
    if row['width_m'] is None:
        issues.append('unresolved crossings')
    if row['contact_error_cells'] is not None and row['contact_error_cells']>1:
        issues.append('contact position')
    for key in ('Linf_p','Linf_u'):
        if row[key]>=tol:
            issues.append(key)
    return issues


def checks(row,frames):
    issues = profile_issues(row,1e-8)
    if (row['alpha_min']< -1e-9 or row['alpha_max']>1+1e-9 or min(row['min_m1'],row['min_m2'])< -1e-9
            or min(row['min_pressure'],row['min_sound_speed_sq'])<=0 or row['peak_cfl']>.4000001):
        issues.append('admissibility or CFL')
    if (row['retries'] or row['repair_patches']
            or row['first_order_steps']!=(row['steps'] if row['order']==1 else 0)):
        issues.append('retries, repairs or order')
    if row['transverse']!=0:
        issues.append('transverse momentum')
    keys = ['peak_transfer_error','peak_inventory_error','signed_density_error']
    keys.extend(prefix+k for k in STATES for prefix in ('balance_','final_balance_','final_exact_'))
    issues.extend(k for k in keys if abs(row[k])>=1e-9)
    if any(f['issues'] for f in frames):
        issues.append('see frame checks')
    return issues


def assess(path,n,order):
    spec = specification(order)
    check(json.loads((path/'input.json').read_text())==spec,f'{path}: wrong generated case')
    axes = grid_axes(path/'grids/tube/coarse',n)
    marker = path/'failure.json'
    if marker.exists():
        failure = json.loads(marker.read_text())
        code = failure['exit_code']
        check((n,order)==(failure['n'],failure['order']) and type(code) is int and code!=0,
              f'{path}: invalid solver failure record')
        return dict(n=n,order=order,issues=[f'solver exit {code}']),[]
    folder = path/'run'
    status = checked_run(folder,spec,device='cpu',level='coarse',blocks=2,shape=(n,1,1),spacing=1/n)
    check(json.loads((folder/'axes.json').read_text())==axes,f'{path}: different saved axes')
    with (folder/'history.csv').open() as stream:
        diagnostics,samples = history(stream,status,n)
    frames = []
    for k,(r,log_dry) in enumerate(samples):
        q = snapshot(folder,status,k,r)
        frame = dict(n=n,order=order,frame=k,step=int(r['step']),
                     **errors(q['alpha1'],q['rho'],q['p'],q['u'],k))
        frame['upwind_subcell_L1_alpha'] = upwind_subcell(n,k,log_dry) if order==1 else None
        bad = profile_issues(frame,1e-7)
        if min(min(q[key]) for key in ('alpha1','alpha2','m1','m2'))< -1e-9:
            bad.append('bounds')
        frame['issues'] = ' / '.join(bad)
        frames.append(frame)
    with (folder/'solution.csv').open() as stream:
        final = final_solution(stream,n,q,samples[-1][0])
    row = dict(n=n,order=order)
    for key in ('steps',*COUNTS,'peak_cfl','alpha_min','alpha_max','min_m1','min_m2','min_pressure','min_sound_speed_sq'):
        row[key] = status[key]
    row.update(diagnostics)
    row.update(final)
    for key in ('L1_rho','L1_alpha'):
        row['rounding_delta_'+key] = frames[-1][key]-row[key]
    row['issues'] = checks(row,frames)
    return row,frames


def compare(rows):
    """Rates are descriptive. Gate only the endpoint reduction on each order."""
    for order in (1,2):
        series = [r for r in rows if r['order']==order]
        check([r['n'] for r in series]==list(SIZES),'incomplete refinement series')
        for i,row in enumerate(series):
            for key in ('L1_rho','L1_alpha'):
                value = row.get(key)
                prior = series[i-1].get(key) if i else None
                row['rate_'+key] = math.log2(prior/value) if value and prior else None
                if i==len(SIZES)-1 and value is not None:
                    if key not in series[0]:
                        row['issues'].append('missing coarse '+key)
                    elif value>=series[0][key]:
                        row['issues'].append('no reduction in '+key)
            row['passed'] = not row['issues']
            row['issues'] = ' / '.join(row['issues'])


def write(path,rows,base_columns):
    # Keep headers and failure rows even when the first solver invocation failed.
    columns = dict.fromkeys(base_columns)
    for row in sorted(rows,key=len,reverse=True):
        columns.update(dict.fromkeys(row))
    with path.open('x',newline='') as stream:
        writer = csv.DictWriter(stream,fieldnames=list(columns),lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:format(v,'.13g') if isinstance(v,float) else v for k,v in row.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out',type=Path,help='run the CPU double study in a new directory')
    mode.add_argument('--read',type=Path,help='rescore a complete archive without running the solver')
    parser.add_argument('--results',type=Path,help='new summary directory for --read')
    args = parser.parse_args()
    if bool(args.read)!=bool(args.results):
        parser.error('use --read with --results, or --out by itself')
    base = (args.out or args.read).resolve()
    target = args.results.resolve() if args.read else base
    if target.exists():
        parser.error(f'{target} exists, choose a new directory')
    if args.out:
        base.mkdir(parents=True)
    rows,frames = [],[]
    for order in (1,2):
        for n in SIZES:
            path = base/f'contact-{n}-p{order}'
            print(path.name,flush=True)
            if args.out:
                solve(path,n,order)
            row,series = assess(path,n,order)
            rows.append(row)
            frames.extend(series)
    compare(rows)
    if args.read:
        target.mkdir(parents=True)
    write(target/'contact_travel.csv',rows,['n','order'])
    write(target/'contact_travel_frames.csv',frames,['n','order','frame','time_s'])
    for row in rows:
        print(row['order'],row['n'],'L1 density',row.get('L1_rho','unavailable'),row['issues'] or 'pass')
    print('Results',target)
    return int(any(not r['passed'] for r in rows))


if __name__=='__main__':
    sys.exit(main())
