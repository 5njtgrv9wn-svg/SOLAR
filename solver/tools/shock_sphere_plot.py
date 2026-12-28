#!/usr/bin/env python3
"""Plot near-axis helium and pressure fields and all fits in a saved shock_sphere batch."""
import argparse
from array import array
import json
import math
from pathlib import Path
import sys
import textwrap

sys.path.insert(0, str(Path(__file__).resolve().parent))
from interfaces import Figure, contours, INK, NOTE, EDGE, GRID, FINE, LIGHT, COARSE, check
from shock_plots import rgb_image
from snapshots import frame_info, FIELDS
import shock_sphere as study


FEATURES = dict(incident='Incident shock', refracted='Refracted wave',
                upstream='Upstream interface', transmitted='Transmitted wave')
LABELS = {'cpu': 'CPU', 'gpu': 'Metal'}
ISSUES = {'outside experimental band': 'Band',
          'position residual exceeds distance uncertainty': 'Residual',
          'unresolved front or ambiguous interface': 'No track',
          'insufficient time coverage': 'Sparse'}
NUMERICAL = dict(rel_mass1='helium mass balance', rel_mass2='air mass balance',
                 rel_momentum_x='x momentum balance', rel_momentum_y='y momentum balance',
                 rel_momentum_z='z momentum balance', rel_energy='energy balance',
                 mass1_drift='helium mass drift', initial_mass1_error='initial helium mass',
                 symmetry='y–z symmetry', end_drift='axial end states',
                 incoming_residual_m='incident wave linearity', impact_shift_us='impact time',
                 parity_p='CPU–Metal pressure agreement', parity_alpha1='CPU–Metal fraction agreement',
                 parity_speed='CPU–Metal speed agreement')
XMIN, XMAX = -.075, .060
YMAX = .0445
W = 272
H = W*2*YMAX/(XMAX-XMIN)
HELIUM = ((0, '#f2f8f8'), (1, FINE))
PRESSURE = ((80, '#326399'), (101.325, '#f8f8f3'), (168, COARSE), (200, '#782e20'))


def rgb(value, stops):
    value = max(stops[0][0], min(stops[-1][0], value))
    for (a, ca), (b, cb) in zip(stops, stops[1:]):
        if value <= b:
            t = (value-a)/(b-a)
            return bytes(round((1-t)*int(ca[i:i+2],16)+t*int(cb[i:i+2],16)) for i in (1,3,5))


def section(folder, status, axes, index):
    """Extract k=0, y >= 0. Mirror the near-axis x-y plane about y=0."""
    fields = FIELDS['compressible']
    raw, t, _ = frame_info(folder, status, index, fields)
    nx, ny, nz = status['shape']
    dx = (axes['x'][-1]-axes['x'][0])/nx
    i0, i1 = (round((x-study.XMIN)/dx) for x in (XMIN, XMAX))
    check(abs(axes['x'][i0]-XMIN) < 1e-12 and abs(axes['x'][i1]-XMAX) < 1e-12
          and axes['y'][0] == axes['z'][0] == 0 and abs(axes['y'][-1]-YMAX) < 1e-12,
          'field window does not align with the mesh')
    def plane(stream, key):
        stream.seek(4*nx*ny*nz*list(fields).index(key))
        v = array('f')
        v.fromfile(stream,nx*ny)
        if sys.byteorder != 'little':
            v.byteswap()
        check(all(map(math.isfinite,v)), f'{raw}: nonfinite {key}')
        return [v[j*nx+i0:j*nx+i1] for j in range(ny)]
    with raw.open('rb') as stream:
        alpha, pressure = plane(stream,'alpha1'), plane(stream,'p')
    check(all(0 <= a <= 1 for row in alpha for a in row) and all(p > 0 for row in pressure for p in row),
          f'{raw}: inadmissible field')
    def image(rows, scale, colors):
        lines = [b''.join(rgb(v*scale,colors) for v in row) for row in rows]
        return rgb_image(lines[::-1]+lines, i1-i0)
    x = axes['x'][i0:i1+1]
    y = [-q for q in axes['y'][:0:-1]] + axes['y']
    levels = [a/study.CORE for row in alpha[::-1]+alpha for a in row]
    return dict(time=t, helium=image(alpha,1,HELIUM), pressure=image(pressure,.001,PRESSURE),
                edges=contours(x,y,levels))


def read_batch(base):
    """Recompute the published scores so an unrelated summary cannot relabel these fields."""
    runs, previous, cpu = [], None, None
    for tag, level, device in study.design((base/'metal').is_dir()):
        run, fits, fields = study.assess(base,tag,level,device)
        study.compare(run,fits,fields,previous,cpu)
        if tag == 'coarse':
            cpu = fields
        run['issues'] = study.failures(run)
        runs.append((run,{f['feature']: f for f in fits}))
        previous = fits
    folder = base/'fine'
    status = json.loads((folder/'status.json').read_text())
    axes = json.loads((folder/'axes.json').read_text())
    panels = [section(folder,status,axes,i) for i in (0,2,4,6)]
    return runs, panels, 500*(axes['z'][0]+axes['z'][1])


def legend(fig, x, y, w, stops, ticks, name):
    low, high = stops[0][0], stops[-1][0]
    fig.parts.append(f'<defs><linearGradient id="{name}">')
    for level, color in stops:
        fig.parts.append(f'<stop offset="{(level-low)/(high-low):.6f}" stop-color="{color}"/>')
    fig.parts.append('</linearGradient></defs>')
    fig.parts.append(f'<rect x="{x}" y="{y}" width="{w}" height="12" fill="url(#{name})" '
                     f'stroke="{EDGE}" stroke-width="0.7"/>')
    for value,label in ticks:
        a = x+w*(value-low)/(high-low)
        fig.path([(a,y+12),(a,y+16)],NOTE,1)
        fig.text(a,y+32,label,14,NOTE,400,'middle')


def maps(fig, run, panels, z_mm):
    size = ' × '.join(str(run[k]) for k in ('nx','ny','nz'))
    device = LABELS[run['device']]
    fig.text(1178,51,'Mach 1.25    /    45 mm diameter',19,INK,600,'end')
    fig.text(42,87,f'{size} cells    /    HLLC    /    {device} {run["precision"]}    /    shock travels left',17)
    fig.text(1178,87,'Times relative to first impact',17,INK,600,'end')
    fig.text(42,147,'A    Helium volume fraction',20,INK,700)
    legend(fig,348,128,225,HELIUM,((0,'0'),(.5,'0.5'),(1,'1')),'helium')
    fig.text(1178,147,f'Near-axis x–y section at z = {z_mm:.3f} mm, mirrored about y = 0',16,NOTE,400,'end')
    fig.text(42,416,'B    Pressure (kPa)',20,INK,700)
    legend(fig,279,396,342,PRESSURE,((80,'≤80'),(101.325,'101.3'),(168,'168'),(200,'≥200')),'pressure')
    fig.path([(785,410),(824,410)],INK,2)
    fig.text(836,416,'Half the initial core helium fraction',16,INK)
    for j,panel in enumerate(panels):
        x = 42+j*288
        time = panel['time']*1e6-run['impact_us']
        fig.text(x+W/2,187,f'{time:+.1f} μs'.replace('-','−'),18,INK,600,'middle')
        for key,y in (('helium',199),('pressure',447)):
            # The physical aspect ratio differs slightly from the pixel count ratio.
            fig.parts.append(f'<image x="{x}" y="{y}" width="{W}" height="{H:.3f}" preserveAspectRatio="none" '
                             f'href="data:image/png;base64,{panel[key]}"/>')
            if key == 'pressure' and panel['edges']:
                paths = [[(x+W*(a-XMIN)/(XMAX-XMIN), y+H*(YMAX-b)/(2*YMAX)) for a,b in line]
                         for line in panel['edges']]
                fig.paths(paths,'white',3.2,'','none')
                fig.paths(paths,INK,1.5,'','none')
            fig.path([(x,y),(x+W,y),(x+W,y+H),(x,y+H),(x,y)],EDGE,1)
        if j == 0:
            fig.path([(x+13,362),(x+13+W*.025/(XMAX-XMIN),362)],INK,2.8)
            fig.text(x+13,354,'25 mm',14,INK,600)
    fig.text(42,657,'Each panel spans x = −75 to +60 mm and y = ±44.5 mm.',16)
    fig.text(1178,657,f'Impact fitted {run["impact_us"]:.1f} μs after initialization.',16,NOTE,400,'end')
    fig.path([(42,677),(1178,677)],EDGE,1)


def measurement(fit):
    """Keep the 50% estimate and the full range, even if threshold order reverses."""
    speeds = [fit[k] for k in ('level25_m_s','speed_m_s','level75_m_s')]
    issues = [ISSUES[k] for k in fit['issues'].split(' / ') if k]
    if '' in speeds:
        check(all(v == '' for v in speeds) and issues, 'missing speed without a tracking issue')
        return None, ' + '.join(issues)
    check(all(math.isfinite(v) for v in speeds), 'nonfinite speed')
    return (min(speeds),speeds[1],max(speeds)), ' + '.join(issues)


def deviation(v, fit):
    return 100*(v/fit['target_m_s']-1)


def extent(runs):
    peak = 10.
    for _,fits in runs:
        for fit in fits.values():
            speed,_ = measurement(fit)
            if speed:
                peak = max(peak, *(abs(deviation(v,fit)) for v in speed))
    return 5*math.ceil((peak+1)/15)


def symbol(fig, x, y, issue, color):
    if issue:
        fig.path([(x-6,y),(x,y-6),(x+6,y),(x,y+6),(x-6,y)],'white',1.2,fill=color)
    else:
        fig.dot(x,y,5.8,'white')
        fig.dot(x,y,4.6,color)


def number(value):
    return (f'{value:.1f}' if abs(value)<10000 else f'{value:.2g}').replace('-','−')


def speeds_panel(fig, runs, row_height, group_height):
    left, right = 361, 791
    tick = extent(runs)
    def X(percent):
        return (left+right)/2+(right-left)*percent/(6*tick)
    fig.text(42,715,'C    Feature speeds',21,INK,700)
    fig.path([(342,709),(381,709)],LIGHT,15)
    fig.text(392,715,'Experimental ±10%',16,INK)
    fig.path([(614,709),(663,709)],FINE,2.6)
    symbol(fig,638,709,False,FINE)
    fig.text(676,715,'50% fit and threshold range',16,INK)
    flagged = sum(bool(r['issues']) for _,fits in runs for r in fits.values())
    if flagged:
        symbol(fig,961,709,True,COARSE)
    fig.text(976,715,f'{flagged} of {len(runs)*4} fits flagged',16,COARSE if flagged else INK,600)
    fig.text(42,753,'Experiment (m/s)',16,INK,600)
    fig.text(42,774,'Window from impact',14)
    fig.text(251,753,'Grid',16,INK,600)
    fig.text(251,774,'Axial cells',14)
    fig.text((left+right)/2,753,'Difference from experiment',16,INK,600,'middle')
    fig.text(887,753,'50%',16,INK,600,'end')
    fig.text(887,774,'m/s',14,NOTE,400,'end')
    fig.text(1028,753,'Range',16,INK,600,'end')
    fig.text(1028,774,'m/s',14,NOTE,400,'end')
    fig.text(1178,753,'Fit check',16,INK,600,'end')
    start, end = 787, 787+4*group_height
    fig.parts.append(f'<rect x="{X(-10):.2f}" y="{start}" width="{X(10)-X(-10):.2f}" '
                     f'height="{end-start}" fill="{LIGHT}"/>')
    for pct in sorted({-10.,10.,*(i*tick for i in range(-3,4))}):
        x = X(pct)
        if pct == 0 or abs(pct) == 10:
            fig.path([(x,start),(x,end)],EDGE,1.2,'4 4' if pct else '')
        else:
            fig.path([(x,start),(x,end)],GRID,1)
        if abs(pct) == 10 and tick > 10:
            continue
        fig.text(x,775,(f'{pct:+g}%' if pct else '0').replace('-','−'),14,NOTE,400,'middle')
    for j,(feature,name) in enumerate(FEATURES.items()):
        top = start+j*group_height
        fig.path([(42,top),(1178,top)],EDGE,1)
        ref = runs[0][1][feature]
        y = top+group_height/2
        fig.text(42,y-17,name,17,INK,600)
        fig.text(42,y+6,f"{ref['target_m_s']:g} ± {ref['tolerance_m_s']:g}",17,INK)
        window = f"{ref['start_us']:g} to {ref['end_us']:g} μs"
        fig.text(42,y+27,window.replace('-','−'),15)
        for i,(run,fits) in enumerate(runs):
            fit = fits[feature]
            speed, issue = measurement(fit)
            y = top+6+(i+.5)*row_height
            color = COARSE if issue else FINE
            strong = 700 if run['series']=='fine' else 400
            fig.text(251,y+5,f"{run['nx']}  {LABELS[run['device']]}",15,INK,strong)
            if speed:
                low, mid, high = speed
                a, x, b = (X(deviation(v,fit)) for v in speed)
                fig.path([(a,y),(b,y)],color,2.4)
                for edge in (a,b):
                    fig.path([(edge,y-4),(edge,y+4)],color,1.7)
                symbol(fig,x,y,issue,color)
                nominal = number(mid)
                span = number(low)+' – '+number(high)
            else:
                nominal = span = '—'
                fig.path([((left+right)/2-54,y),((left+right)/2+54,y)],'white',21)
                fig.text((left+right)/2,y+5,'Unresolved',15,COARSE,600,'middle')
            fig.text(887,y+5,nominal,16,INK,strong,'end')
            fig.text(1028,y+5,span,15,NOTE,400,'end')
            fig.text(1178,y+5,issue or 'Pass',14,COARSE if issue else NOTE,600 if issue else 400,'end')
    fig.path([(42,end),(1178,end)],EDGE,1)


def figure(runs, panels, z_mm):
    check(len(panels)==4 and len(runs) in (3,4) and runs[-1][0]['series']=='fine', 'incomplete study')
    for _,fits in runs:
        check(set(fits)==set(FEATURES) and all(math.isclose(f['tolerance_m_s'],.1*f['target_m_s'])
                                              for f in fits.values()), 'unexpected reference or band')
    row_height, group_height = 25, 12+25*len(runs)
    bottom = 787+4*group_height
    notes = []
    for run,_ in runs:
        if run['issues']:
            label = f"{run['nx']} {LABELS[run['device']]} failed numerical checks for "
            names = [NUMERICAL.get(k,k.replace('_',' ')) for k in run['issues']]
            notes.extend(textwrap.wrap(label+', '.join(names)+'.',115))
    fig = Figure('A shock strikes a helium–air sphere',
                 'Four near-axis sections show helium fraction and pressure. The speed chart compares '
                 'all grids with experimental estimates. The shaded region spans ±10% of each measurement.',
                 bottom+137+22*len(notes))
    maps(fig,runs[-1][0],panels,z_mm)
    speeds_panel(fig,runs,row_height,group_height)
    fig.text(42,bottom+29,'Ranges span the 25%, 50% and 75% fits. Band means a fit falls outside ±10%. Residual means the track deviates too far from a straight line.',15,INK)
    fig.text(42,bottom+53,'Sparse indicates insufficient time coverage. No track indicates an unresolved front or ambiguous interface.',15,INK)
    for i,line in enumerate(notes):
        fig.text(42,bottom+78+i*22,line,15,COARSE,600)
    y = bottom+22*len(notes)
    fig.path([(42,y+76),(1178,y+76)],GRID,1)
    fig.text(42,y+106,'Haas & Sturtevant (1987), Table 2    /    Spherical bubble    /    SOLAR fit windows',16)
    fig.text(1178,y+106,'Speeds positive towards decreasing x',16,NOTE,400,'end')
    return '\n'.join(fig.parts+['</g></svg>',''])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--read',type=Path,required=True,help='complete shock_sphere run directory')
    parser.add_argument('--out',type=Path,required=True,help='new standalone .svg file')
    args = parser.parse_args()
    if args.out.exists() or args.out.suffix.lower() != '.svg':
        parser.error('choose a new .svg output file')
    svg = figure(*read_batch(args.read.resolve()))
    args.out.parent.mkdir(parents=True,exist_ok=True)
    with args.out.open('x',encoding='utf-8') as stream:
        stream.write(svg)
    print(args.out)


if __name__ == '__main__':
    main()
