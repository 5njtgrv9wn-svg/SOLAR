#!/usr/bin/env python3
"""Static plots of the published shock cases from numerical fields and independent references."""
from array import array
import argparse
import base64
import csv
import json
import math
from pathlib import Path
import struct
import zlib

from interfaces import Figure, INK, NOTE, EDGE, GRID, FINE, LIGHT, COARSE, check

ROOT = Path(__file__).resolve().parents[2]


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def rgb_image(lines, width):
    """Encode an RGB field in a static PNG using lossless row differencing."""
    def chunk(tag, data):
        return struct.pack('>I',len(data))+tag+data+struct.pack('>I',zlib.crc32(tag+data))
    raw = bytearray()
    for row in lines:
        check(len(row)==3*width,'incomplete image row')
        raw.append(1)
        raw.extend((v-row[j-3])&255 if j>=3 else v for j,v in enumerate(row))
    header = struct.pack('>2I5B',width,len(lines),8,2,0,0,0)
    png = b'\x89PNG\r\n\x1a\n'+chunk(b'IHDR',header)+chunk(b'IDAT',zlib.compress(raw,9))+chunk(b'IEND',b'')
    return base64.b64encode(png).decode('ascii')


def panel(folder,idx):
    meta = json.loads((folder/f'fields_{idx:06}.json').read_text())
    shape = meta['shape']
    nz, nx = shape[1],shape[3]
    axes = json.loads((folder/'axes.json').read_text())
    check(shape[2] == 1 and axes['z'][0] == 0 and abs(axes['z'][-1]-.0445)<1e-10,'expected a half-cylinder')
    dx = (axes['x'][-1]-axes['x'][0])/nx
    check(abs(dx*nz-.0445)<1e-10,'expected square cells')
    i0,i1 = (round((x-axes['x'][0])/dx) for x in (-.125,.060))
    def get(name):
        a = array('f')
        with (folder/meta['file']).open('rb') as f:
            f.seek(4*nx*nz*meta['variables'].index(name))
            a.fromfile(f,nx*nz)
        return a
    alpha, p = get('alpha1'), get('p')
    # Color the local fields, then reflect about the specified symmetry plane.
    # Fixed scale for pressure and the centred pressure difference in all frames.
    lines = []
    for k in range(nz):
        line = bytearray()
        for i in range(i0,i1):
            n = k*nx+i
            a = min(1,max(0,alpha[n]/.95))
            w = min(1,max(0,(p[n]-101325)/57735))
            gx = p[n+1]-p[n-1]
            gz = p[n+nx if k+1<nz else n]-p[n-nx if k>0 else n]
            g = 1-math.exp(-math.hypot(gx,gz)/9500)
            base = (244-35*w,249-25*w,251-15*w)
            for b,h,c in zip(base,(5,119,126),(187,66,18)):
                line.append(round(((1-a)*b+a*h)*(1-g)+g*c))
        lines.append(line)
    return rgb_image(lines[::-1]+lines,i1-i0),meta['time']


def bubble(study,out):
    folder=study/'fine'
    fit=json.loads((folder/'fit.json').read_text())
    run=json.loads((folder/'status.json').read_text())
    check(run['status']=='complete' and run['frames']==17,'missing shock frames')
    size = ' × '.join(str(run['shape'][k]) for k in (0,2))
    fig = Figure('A shock crosses a helium cylinder',
                 'Four computed snapshots and six feature speeds compared with the experimental uncertainty bands.',1080)
    fig.text(42,88,f'Mach 1.22   /   {size} cells   /   HLLC   /   shock travels left',18)
    for x,c,title in ((715,FINE,'Helium-rich gas'),(949,COARSE,'Pressure gradient')):
        fig.dot(x,82,7,c)
        fig.text(x+17,88,title,17,INK)
    w=550
    h=w*89/185
    for n,idx in enumerate((0,6,11,16)):
        x,y=42+586*(n%2),156+320*(n//2)
        payload,t=panel(folder,idx)
        label=('Initial state','Refraction','Jet formation','Distorted interface')[n]
        fig.text(x,y-13,label,19,INK,700)
        fig.text(x+w,y-13,'t = %d μs' % round(t*1e6),17,NOTE,400,'end')
        fig.parts.append(f'<image x="{x}" y="{y}" width="{w}" height="{h:.3f}" href="data:image/png;base64,{payload}"/>')
        fig.path([(x,y),(x+w,y),(x+w,y+h),(x,y+h),(x,y)],EDGE,1)
        if n==0:
            fig.path([(x+19,y+h-22),(x+19+50*w/185,y+h-22)],INK,3)
            fig.text(x+19,y+h-32,'50 mm',15,INK)
    fig.text(42,776,'The half-domain is mirrored across its symmetry plane. Times start at initialization. Fitted impact occurs at %.1f μs.' %
             (1e6*fit['impact_s']),16)
    fig.path([(42,795),(1178,795)],EDGE,1)
    fig.text(42,828,'Feature speeds',21,INK,700)
    fig.text(42,854,'Experiment in m/s',15)
    fig.text(331,854,'Relative difference from experiment',15)
    fig.text(1177,854,'Computed m/s',15,NOTE,400,'end')
    fig.dot(777,822,6,FINE)
    fig.text(790,828,'Computed',16,INK)
    fig.path([(905,822),(940,822)],'#bfdfdc',10)
    fig.text(953,828,'Experimental uncertainty',16,INK)
    left,right=330,1010
    def X(pct):
        return left+(right-left)*(pct+12)/24
    for t in (-10,-5,0,5,10):
        fig.path([(X(t),866),(X(t),1033)],EDGE if t==0 else GRID,1)
        fig.text(X(t),1058,('%+g%%'%t if t else '0').replace('-','−'),15,NOTE,400,'middle')
    for i,r in enumerate(fit['results']):
        y=879+28*i
        target=r['target_m_s']
        pct=r['tolerance_m_s']*100/target
        x=X((r['speed_m_s']/target-1)*100)
        fig.text(42,y+5,r['feature'].capitalize(),16,INK,600)
        fig.text(262,y+5,'%g ± %g' % (target,r['tolerance_m_s']),16,NOTE,400,'end')
        fig.path([(X(-pct),y),(X(pct),y)],'#bfdfdc',9)
        fig.dot(x,y,7,'white')
        fig.dot(x,y,5.5,FINE if not r['issues'] else COARSE)
        fig.text(1177,y+5,'%.1f'%r['speed_m_s'],17,INK,600,'end')
    fig.save(out/'shock-bubble.svg')


def tubes(study,out):
    fig = Figure('Water–air release at 240 μs',
                 'Right-going contact and shock in two liquid releases. Curves show cell averages and the independent solution.',720)
    fig.text(42,88,'CPU double   /   two blocks   /   CFL 0.4   /   positive-pressure correction enabled',17)
    fig.key(826,87,'Exact',INK,'6 4')
    fig.key(981,87,'Computed',FINE)
    for i,(name,n,xlim,ticks) in enumerate((('guisset',1000,(.805,.869),(.81,.82,.83,.84,.85,.86)),
                                          ('wong',1200,(.898,.962),(.90,.91,.92,.93,.94,.95,.96)))):
        x=100+i*598
        path=study/f'{name}-{n}-p2'
        ref,data=[rows(p) for p in (path/'exact.csv',path/'run/solution.csv')]
        info=next(r for r in rows(study/'tubes.csv') if r['case']==name and r['order']=='2' and int(r['n'])==n)
        fig.text(x,151,('%s   /   %d cells' % (name.capitalize(),n)),22,INK,700)
        for j,(key,scale,yl,tick,label) in enumerate((('alpha',1,(-.05,1.08),(0,.5,1),'Water fraction'),
                                                        ('u',1,(-12,560),(0,250,500),'Velocity (m/s)'))):
            y=179+j*214
            point=fig.axes(x,y,473,174,xlim,yl,ticks,tick,'x (m)' if j else '',label)
            for samples,color,dash in ((data,FINE,''),(ref,INK,'7 4')):
                pts=[point(float(r['x']),float(r[key])/scale) for r in samples if xlim[0]<=float(r['x'])<=xlim[1]]
                fig.path(pts,color,2.7 if not dash else 2,dash)
        fig.text(x,657,'Contact error   %.2f mm    /    shock error   %.2f mm' %
                 (1000*float(info['contact_error']),1000*float(info['shock_error'])),17,INK,600)
        fig.text(x,687,'Minimum stage pressure   %.3g Pa    /    %s local corrections' %
                 (float(info['min_pressure_Pa']),info['repair_patches']),16)
    fig.save(out/'shock-tubes.svg')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--bubble',type=Path,default=ROOT/'runs/shock_bubble/series')
    cli.add_argument('--tubes',type=Path,default=ROOT/'runs/tubes/series')
    cli.add_argument('--out',type=Path,default=ROOT/'docs/results')
    args=cli.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    bubble(args.bubble,args.out)
    tubes(args.tubes,args.out)
