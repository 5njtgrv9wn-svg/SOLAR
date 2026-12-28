#!/usr/bin/env python3
"""Compare five verified settling runs and the experimental sampling interval."""
import argparse
from array import array
import csv
import json
import math
from pathlib import Path
import sys

if __package__:
    from . import settling
    from .interfaces import COARSE, DASH, EDGE, FINE, GRID, INK, LIGHT, NOTE, Figure, contours
    from .snapshots import FIELDS, check, frame_info
else:
    import settling
    from interfaces import COARSE, DASH, EDGE, FINE, GRID, INK, LIGHT, NOTE, Figure, contours
    from snapshots import FIELDS, check, frame_info


def trajectory(folder):
    with (folder/'history.csv').open() as file:
        data = [(float(r['time']),-1000*float(r['rise_speed']),float(r['centroid_z'])) for r in csv.DictReader(file)]
    return [(t,u,1000*(data[0][2]-z)) for t,u,z in data]


def outline(folder):
    axes = json.loads((folder/'axes.json').read_text())
    status = json.loads((folder/'status.json').read_text())
    raw,_,_ = frame_info(folder,status,status['frames']-1,FIELDS['lowspeed'])
    fraction = array('f')
    with raw.open('rb') as stream:
        fraction.fromfile(stream, status['cells'])
    if sys.byteorder == 'big':
        fraction.byteswap()
    with (folder/'history.csv').open() as stream:
        for row in csv.DictReader(stream):
            zc = float(row['centroid_z'])
    paths = contours(axes['x'],axes['z'],fraction)
    return [[(side*1000*x,1000*(z-zc)) for x,z in path] for path in paths for side in [-1,1]]


def reduce_points(rows, count=650):
    stride = max(1,len(rows)//count)
    return rows[:-1:stride] + rows[-1:]


def plot(batch, results, target):
    radius, ref = (1000*v for v in settling.experiment())
    fig = Figure('An aqueous drop falling through silicone oil',
                 'Phase velocity after release, fitted speed for five variants, travel through the '
                 'experimental window and two mirrored axisymmetric fraction contours.',945)
    fig.text(42,87,f'{2*radius:.1f} mm diameter    /    dynamic viscosity of oil 0.299 Pa s    /    '
             f'measured descent speed {ref:g} mm/s',18)
    fig.text(43,150,'Acceleration from rest',22,INK,700)
    fig.key(102,180,'Base',INK)
    fig.key(240,180,'Finer grid',FINE)
    fig.key(419,180,'Experiment',COARSE,DASH)
    xy = fig.axes(103,206,454,212,(0,3.2),(0,32),[0,.8,1.6,2.4,3.2],[0,8,16,24,32],
                  'Time after release (s)','Phase speed (mm/s)')
    fig.path([xy(0,ref),xy(3.2,ref)],COARSE,2,DASH)
    for name,color,width in [('base',INK,3.8),('fine',FINE,2.2)]:
        data = trajectory(batch/name)
        check(all(0<=t<=3.2 and 0<=u<=32 for t,u,_ in data), 'velocity outside plotted range')
        fig.path([xy(t,u) for t,u,_ in reduce_points(data)],color,width)

    fig.text(629,150,'Descent speed by run',22,INK,700)
    fig.dot(640,175,5,FINE)
    fig.text(655,180,'Centroid fit',16,INK)
    fig.dot(801,175,5,INK)
    fig.dot(801,175,3,'white')
    fig.text(815,180,'Phase mean',16,INK)
    fig.key(967,180,'Experiment',COARSE,DASH)
    tags = ['base','fine','half','wide','long']
    speeds = [1000*results[t]['speed_m_s'] for t in tags]
    means = [1000*results[t]['phase_mean_m_s'] for t in tags]
    labels = ['Base','Finer grid','Half step','Wider tank','10 s run']
    station = results['long']['station_speed_m_s']
    if station is not None:
        speeds.append(1000*station)
        labels.append('240–260 mm')
    lo = math.floor((min(speeds+means+[ref])-.06)*4)*.25
    hi = math.ceil((max(speeds+means+[ref])+.06)*4)*.25
    stride = next(d for d in (.125,.25,.5,1.,2.,4.,8.,16.) if (hi-lo)/d<=5)
    ticks = [i*stride for i in range(math.ceil(lo/stride), math.floor(hi/stride)+1)]
    xval = fig.axes(765,206,318,212,(lo,hi),(0,6),ticks,[],'Speed (mm/s)','')
    fig.path([xval(ref,0),xval(ref,6)],COARSE,2,DASH)
    for i,(name,v) in enumerate(zip(labels,speeds)):
        x,y = xval(v,5.5-i)
        fig.text(749,y+6,name,16,INK,400,'end')
        if i<len(means):
            a,_ = xval(means[i],0)
            fig.path([(a,y),(x,y)],EDGE,1.5)
            fig.dot(a,y,5,INK)
            fig.dot(a,y,3,'white')
        fig.dot(x,y,5,FINE)
        fig.text(1166,y+6,f'{v:.3f}',16,INK,600,'end')

    fig.path([(43,502),(1177,502)],GRID,1.5)
    fig.text(43,542,'At the measurement station',22,INK,700)
    fig.text(43,574,'Centroid travel in the 10 s run',17)
    travel = [(t,d) for t,u,d in trajectory(batch/'long') if t>=8]
    check(travel and abs(travel[-1][0]-10)<1e-10, 'incomplete 10 s trajectory')
    low = 10*math.floor(min(239,travel[0][1])/10)
    high = 10*math.ceil(max(261,travel[-1][1])/10)
    left,top,width,height = 103,606,454,212
    top_band = top+height*(high-260)/(high-low)
    bottom_band = top+height*(high-240)/(high-low)
    fig.path([(left,top_band),(left+width,top_band),(left+width,bottom_band),
              (left,bottom_band),(left,top_band)],LIGHT,0,'',LIGHT)
    xy = fig.axes(left,top,width,height,(8,10),(low,high),[8,8.5,9,9.5,10],
                  list(range(low,high+1,20)),'Time after release (s)','Travel (mm)')
    for d in (240,260):
        fig.path([xy(8,d),xy(10,d)],FINE,1,'4 4')
    fig.path([xy(t,d) for t,d in reduce_points(travel)],INK,3)
    fig.text(left+12,(top_band+bottom_band)/2+5,'240–260 mm',15,FINE,700)
    fig.text(629,542,'Shape relative to the centroid',22,INK,700)
    fig.text(629,574,'Final 0.5 contours mirrored about the axis',17)
    pos = fig.axes(696,606,212,212,(-5,5),(-5,5),[-4,-2,0,2,4],[-4,-2,0,2,4],
                   'Radial offset (mm)','Height (mm)')
    circle = [pos(radius*math.cos(i*math.pi/128),radius*math.sin(i*math.pi/128)) for i in range(257)]
    for tag,color,width in [('fine',FINE,3.4),('long',INK,1.6)]:
        for line in outline(batch/tag):
            check(all(max(abs(x),abs(z))<=5 for x,z in line), 'shape outside plotted range')
            fig.path([pos(x,z) for x,z in line],color,width)
    fig.path(circle,COARSE,1.5,'4 4')
    fig.key(947,641,'Initial sphere',COARSE,'4 4')
    fig.key(947,684,'Finer grid, 3.2 s',FINE)
    fig.key(947,727,'Long run, 10 s',INK)
    ratio = results['long']
    fig.text(947,778,'Late height / width',16)
    fig.text(947,807,f"{ratio['min_aspect']:.3f} to {ratio['max_aspect']:.3f}",21,INK,600)
    fig.text(43,915,'Each run uses the last 0.8 s for its centroid fit and phase mean. The 240–260 mm fit uses the crossing times.',16)
    check(not target.exists(),f'refusing to replace {target}')
    fig.save(target)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--read',required=True,type=Path,help='completed batch with grids')
    p.add_argument('--out',required=True,type=Path,help='new SVG file')
    a = p.parse_args()
    results = {tag:settling.evaluate(a.read,tag) for tag in settling.VARIANTS}
    plot(a.read,results,a.out)


if __name__ == '__main__':
    main()
