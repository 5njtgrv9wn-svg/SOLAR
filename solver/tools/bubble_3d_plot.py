#!/usr/bin/env python3
"""Plot validated bubble trajectories and unsmoothed central sections."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

if __package__:
    from . import bubble_3d as study
    from .interfaces import Figure, contours, check, COARSE, DASH, EDGE, FINE, GRID, INK, NOTE
else:
    import bubble_3d as study
    from interfaces import Figure, contours, check, COARSE, DASH, EDGE, FINE, GRID, INK, NOTE

MID='#66509a'
STYLES={'coarse':(COARSE,'7 5',2.1), 'medium':(MID,'2 5',2.4), 'fine':(FINE,'',2.8)}


def series(folder):
    with (folder/'history.csv').open() as f:
        return [(float(r['time']),float(r['rise_speed'])) for r in csv.DictReader(f)]


def midplane(folder,at):
    """Interpolate in y between the two rows at equal distance from 0.5."""
    meta=json.loads((folder/'status.json').read_text())
    n=meta['shape'][0]
    idx=round(at/.125)
    raw,t,step=study.frame_info(folder,meta,idx,study.FIELDS['lowspeed'])
    check(abs(t-at)<1e-11 and n%2==0 and meta['shape']==[n,n,2*n],'unexpected mesh or snapshot')
    with (folder/'history.csv').open() as f:
        row=next(r for r in csv.DictReader(f) if int(r['step'])==step)
    z=float(row['centroid_z'])
    a=study.read_field(raw,n,0)
    b=[]
    for k in range(2*n):
        start=(k*n+n//2)*n
        b.extend(.5*(v+w) for v,w in zip(a[start-n:start],a[start:start+n]))
    x=[i/n-.5 for i in range(n+1)]
    h=[k/n-z for k in range(2*n+1)]
    return contours(x,h,b)


def plot(base,runs,target):
    check(not target.exists(),'choose a new output file')
    fixed,peaks=study.references()
    records={r['variant']:r for r in runs}
    last=records['fine']
    engine='Metal single' if last['device']=='gpu' else 'CPU double'
    fig=Figure('Rise in a three-dimensional no-slip box',
               'Rise speed over the first three seconds, enlarged peak, central fraction contours and numerical references.',967)
    fig.text(43,87,f'Initial diameter 0.5 m    /    1 × 1 × 2 m box    /    eight blocks    /    {engine}',18)
    for i,(tag,(color,dash,_)) in enumerate(STYLES.items()):
        fig.key(44+173*i,151,'N = '+str(records[tag]['N']),color,dash)
    fig.dot(625,146,5,INK)
    fig.text(640,152,'Turek et al.',17,INK)
    for x,method in [(808,'ALEₙ-SP'),(971,'Eulerian-SP')]:
        fig.dot(x,146,6,INK)
        fig.dot(x,146,4,'white')
        if x==971:
            fig.dot(x,146,2,INK)
        fig.text(x+16,152,method,17,INK)
    data={name:series(base/name) for name in STYLES}
    for i in (0,1):
        x=103+586*i
        t0=.625 if i else 0
        lo,hi=(.34,.365) if i else (0,.40)
        points=[(t,u) for line in data.values() for t,u in line if t>=t0-1e-10]
        tick=.005 if i else .1
        lo=min(lo,tick*math.floor(min(u for t,u in points)/tick))
        hi=max(hi,tick*math.ceil(max(u for t,u in points)/tick))
        ticks=[lo+k*tick for k in range(round((hi-lo)/tick)+1)]
        if len(ticks)>8:
            ticks=ticks[::math.ceil(len(ticks)/8)]
        fig.text(x,198,'Peak and later motion' if i else 'Acceleration and rise',21,INK,650)
        xy=fig.axes(x,222,467,225,(t0,3),(lo,hi),([.75,1,1.5,2,2.5,3] if i else [0,.5,1,1.5,2,2.5,3]),
                    ticks,'Time (s)','Rise speed (m/s)')
        for name,(color,dash,width) in STYLES.items():
            fig.path([xy(t,u) for t,u in data[name] if t>=t0-1e-10],color,width,dash)
        for t,r in fixed.items():
            fig.dot(*xy(t,r['speed_m_s']),5,INK)
        if i:
            for method,r in peaks.items():
                pt=xy(r['peak_time_s'],r['peak_m_s'])
                fig.dot(*pt,6,INK)
                fig.dot(*pt,4,'white')
                if 'Eulerian' in method:
                    fig.dot(*pt,2,INK)
    fig.path([(43,530),(1177,530)],GRID,1.4)
    fig.text(43,568,'Cross-sections at midspan',22,INK,700)
    fig.text(43,599,'Central plane through y = 0.5 m, centred at each height',16)
    fig.text(633,568,'Finest mesh and numerical benchmarks',22,INK,700)
    for i,t in enumerate((1,3)):
        x=76+i*281
        target_width=fixed[t]['width_D']*.5
        target_height=fixed[t]['height_D']*.5
        xy=fig.axes(x,657,215,181,(-.35,.35),(-.295,.295),[-.3,0,.3],[-.25,0,.25],
                    'Offset (m)','',labels=(i==0))
        fig.text(x+107,641,f'{t} s',17,INK,650,'middle')
        for tag,(color,dash,width) in STYLES.items():
            for line in midplane(base/tag,t):
                check(all(abs(a)<.35 and abs(b)<.295 for a,b in line),'contour outside axes')
                fig.path([xy(a,b) for a,b in line],color,width,dash)
        # Reported extents need not straddle the volume centroid symmetrically.
        # Position the reference bars clear of the curves, without inventing a profile.
        fig.path([xy(-target_width/2,-.268),xy(target_width/2,-.268)],INK,2)
        fig.path([xy(.325,-target_height/2),xy(.325,target_height/2)],INK,2)
    for x,label in [(633,'Quantity'),(944,'SOLAR'),(1057,'Reference'),(1174,'Difference')]:
        fig.text(x,611,label,15,NOTE,550,'start' if x==633 else 'end')
    rn=peaks['GNZ_ALEn_SP']
    values=[
        ('Speed at 1 s (m/s)',last['speed_1_m_s'],fixed[1.]['speed_m_s'],5),
        ('Speed at 3 s (m/s)',last['speed_3_m_s'],fixed[3.]['speed_m_s'],5),
        ('Peak speed (m/s)',last['peak_m_s'],rn['peak_m_s'],4),
        ('Peak time (s)',last['peak_s'],rn['peak_time_s'],4),
        ('Height at 3 s (m)',last['final_z_m'],rn['final_z_m'],4)]
    for i,(name,v,r,decimals) in enumerate(values):
        y=649+40*i
        fig.path([(633,y-25),(1176,y-25)],GRID,1)
        fig.text(633,y,name,17,INK)
        delta=f'{v-r:+.{decimals}f}'.replace('-','−')
        for x,s,c in [(944,f'{v:.{decimals}f}',FINE),(1057,f'{r:.{decimals}f}',INK),(1174,delta,NOTE)]:
            fig.text(x,y,s,17,c,600 if c==FINE else 400,'end')
    fig.text(633,852,'Turek et al. give both fixed-time speeds.',16)
    fig.text(633,878,'Peak and final-height values use the ALEₙ-SP row of Garcke et al.',16)
    fig.path([(43,907),(1177,907)],GRID,1.4)
    fig.text(43,940,'The lines show raw 0.5 contours. Black bars give the reference spans. The vertical and horizontal scales match.',16)
    fig.save(target)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--read',required=True,type=Path,help='completed three-grid batch')
    p.add_argument('--out',required=True,type=Path,help='new SVG file')
    a=p.parse_args()
    metal=json.loads((a.read/'coarse/status.json').read_text())['device']=='gpu'
    results=[study.evaluate(a.read,tag,metal)[0] for tag in STYLES]
    plot(a.read,results,a.out)


if __name__=='__main__':
    sys.exit(main())
