#!/usr/bin/env python3
"""Plot diagonal water sections and full-volume errors from a saved deformation batch."""
import argparse
from array import array
import json
import math
from pathlib import Path
import sys
import textwrap

sys.path.insert(0, str(Path(__file__).resolve().parent))
import deformation as study
from interfaces import Figure, INK, NOTE, EDGE, GRID, FINE, LIGHT, COARSE, check
from shock_plots import rgb_image
from shock_sphere_plot import legend, rgb
from snapshots import frame_info, FIELDS


DEVICE = {'cpu': 'CPU', 'gpu': 'Metal'}
DIAGONAL = math.sqrt(2)
W = 334
H = W*DIAGONAL
WATER = ((0, '#f2f8f8'), (.25, '#9ddbd3'), (1, FINE))
CHANGE = ((-1, '#183e74'), (-.25, '#619ac7'), (0, '#f7f8f7'), (.25, '#eea571'), (1, '#a63614'))
# Full-domain E1 in m³ for the unit cube. Both references use Table 4.
CIFANI = {32: .00918, 64: .00311, 128: .000906}
OWKES = {32: .006978, 64: .002096, 128: .0005625}


def diagonal(stream, n):
    """Return C(i,j,j) with x fastest, in order of increasing s = sqrt(2) y."""
    # Off-diagonal cells intersect the section only on edges, if at all.
    offset = list(FIELDS['lowspeed']).index('alpha1')*n**3
    rows = []
    for j in range(n):
        stream.seek(4*(offset+(j*n+j)*n))
        values = array('f')
        values.fromfile(stream,n)
        if sys.byteorder != 'little':
            values.byteswap()
        check(all(-1e-6 <= v <= 1+1e-6 for v in values), 'invalid water fraction in diagonal section')
        rows.append(values)
    return rows


def sections(folder, n):
    status = json.loads((folder/'status.json').read_text())
    check(status['shape'] == [n]*3, 'incompatible diagonal mesh')
    result = []
    for i in (0,4,8):
        raw, t, step = frame_info(folder,status,i,FIELDS['lowspeed'])
        check(t == i*study.PERIOD/8 and step == 3*i*n, f'{raw}: wrong frame time or step')
        with raw.open('rb') as stream:
            result.append(diagonal(stream,n))
    return result


def read_batch(base):
    """Use the benchmark scorer so the figure and slices come from the same verified archive."""
    rows = []
    cpu = previous = coarse = None
    for tag,n,device in study.design((base/'metal32').is_dir()):
        row,_,fields = study.assess(base,tag,n,device)
        if n == 32:
            coarse = row
        if tag == 'cpu32':
            cpu = fields
        study.checks(row,previous,coarse,cpu,fields)
        previous = row
        rows.append(row)
    fine = rows[-1]
    return rows, sections(base/fine['series'],fine['n'])


def pixels(rows, zoom, palette):
    """Keep cell boundaries sharp in viewers without SVG image-rendering support."""
    n = len(rows)
    lo,hi = (n//8, 5*n//8) if zoom else (0,n)
    k = math.ceil(H/(hi-lo))
    lines = []
    for row in reversed(rows[lo:hi]):
        line = b''.join(rgb(value,palette)*k for value in row[lo:hi])
        lines.extend([line]*k)
    return rgb_image(lines,k*(hi-lo))


def map_panel(fig, x, title, subtitle, rows, zoom=False, error=False):
    y = 186
    scale = 2*W if zoom else W
    origin = .125 if zoom else 0.
    def point(a, s):
        return x+scale*(a-origin), y+H-scale*(s-DIAGONAL*origin)
    fig.text(x,147,title,20,INK,700)
    fig.text(x,171,subtitle,16)
    data = pixels(rows,zoom,CHANGE if error else WATER)
    fig.parts.append(f'<image x="{x}" y="{y}" width="{W}" height="{H:.5f}" preserveAspectRatio="none" '
                     f'style="image-rendering:pixelated" href="data:image/png;base64,{data}"/>')
    fig.path([(x,y),(x+W,y),(x+W,y+H),(x,y+H),(x,y)],EDGE,1)
    xticks = (.2,.3,.4,.5,.6) if zoom else (0,.25,.5,.75,1)
    sticks = (.2,.4,.6,.8) if zoom else (0,.2,.4,.6,.8,1,1.2,1.4)
    for v in xticks:
        a,_ = point(v,0)
        fig.path([(a,y+H),(a,y+H+5)],EDGE,1)
        fig.text(a,y+H+21,f'{v:g}',14,NOTE,400,'middle')
    for v in sticks:
        _,b = point(0,v)
        fig.path([(x-5,b),(x,b)],EDGE,1)
        fig.text(x-9,b+5,f'{v:g}',14,NOTE,400,'end')
    if not error:
        # Analytic intersection of the initial sphere with y=z. Never fit to the returned field.
        cx,cy = point(.35,DIAGONAL*.35)
        for color,width in (('white',3.8),(INK,1.8)):
            fig.parts.append(f'<circle cx="{cx:.3f}" cy="{cy:.3f}" r="{scale*.15:.3f}" fill="none" '
                             f'stroke="{color}" stroke-width="{width}" stroke-dasharray="6 4"/>')


def maps(fig, row, planes):
    check(len(planes) == 3 and all(len(p) == row['n'] and all(len(r) == row['n'] for r in p)
                                    for p in planes), 'incomplete diagonal sections')
    initial,mid,final = planes
    delta = [[v-u for u,v in zip(a,b)] for a,b in zip(initial,final)]
    fig.text(1178,51,f"{row['n']}³ cells    /    {DEVICE[row['device']]} {row['precision']}",19,INK,600,'end')
    fig.text(42,87,'Prescribed 3D transport    /    Unit cube    /    Section at y = z',17)
    fig.text(1178,87,'Horizontal x and vertical s = √2 y in metres, equal scale',17,INK,400,'end')
    map_panel(fig,78,'A    Flow reversal','Water fraction C at 1.5 s',mid)
    map_panel(fig,461,'B    Return','Water fraction C at 3 s    /    2× detail',final,True)
    map_panel(fig,844,'C    Local return error','C at 3 s minus C at 0 s    /    2× detail',delta,True,True)
    fig.text(78,715,'Water',16,INK,600)
    legend(fig,150,704,250,WATER,((0,'0'),(.25,'0.25'),(.5,'0.5'),(.75,'0.75'),(1,'1')),'water')
    fig.path([(461,710),(503,710)],INK,2,'6 4')
    fig.text(514,715,'Initial sphere, radius 0.15 m',16,INK,600)
    fig.text(461,736,'B and C cover x and y from 0.125 to 0.625 m.',15)
    legend(fig,859,704,305,CHANGE,((-1,'−1'),(-.25,'−0.25'),(0,'0'),(.25,'+0.25'),(1,'+1')),'change')
    fig.path([(42,759),(1178,759)],EDGE,1)


def symbol(fig, kind, x, y):
    if kind == 'solar':
        fig.dot(x,y,5.8,'white')
        fig.dot(x,y,4.6,FINE)
    elif kind == 'cifani':
        fig.path([(x-7,y-7),(x+7,y-7),(x+7,y+7),(x-7,y+7),(x-7,y-7)],COARSE,2)
    else:
        fig.path([(x,y-10),(x+10,y),(x,y+10),(x-10,y),(x,y-10)],INK,2)


def trend(fig, rows):
    device = rows[-1]['device']
    series = [(r['n'],r['E1']) for r in rows if r['device'] == device]
    values = {n:v for n,v in series if v > 0}
    fig.text(42,797,'D    L1 return error across the cube',20,INK,700)
    for x,kind,name in ((56,'solar','Solar '+DEVICE[device]), (221,'cifani','gVoFoam'), (362,'owkes','Owkes & Desjardins')):
        symbol(fig,kind,x,826)
        fig.text(x+17,831,name,15,INK)
    # Logarithmic axes in both dimensions. Report published grids only, with no interpolated N=96 point.
    all_values = [*CIFANI.values(),*OWKES.values(),*values.values()]
    low = min(.0005,min(all_values))*.82
    high = max(.01,max(all_values))*1.22
    def point(n,v):
        return 134+378*math.log2(n/32)/2, 855+194*math.log(high/v)/math.log(high/low)
    step = math.log10(high/low)
    if step < 2.6:
        ticks = [i*10.**p for p in range(math.floor(math.log10(low)),0) for i in (1,2,5)]
    else:
        ticks = [10.**p for p in range(math.floor(math.log10(low)),0,math.ceil(step/6))]
    for tick in ticks:
        if low <= tick <= high:
            _,y = point(32,tick)
            fig.path([(114,y),(532,y)],GRID,1)
            fig.text(105,y+5,f'{tick:g}',14,NOTE,400,'end')
    for n in (32,64,96,128):
        x,_ = point(n,low)
        fig.path([(x,855),(x,1049)],GRID,1)
        fig.text(x,1071,n,15,NOTE,400,'middle')
    fig.path([(114,855),(114,1049),(532,1049)],EDGE,1.2)
    fig.text(42,952,'E1 (m³)',16,INK,600,'middle',True)
    label = 'Cells per side, N    /    Log scales'
    if len(values) != len(series):
        label += ', zero omitted'
    fig.text(323,1096,label,16,INK,600,'middle')
    for a,b in zip(series,series[1:]):
        if a[1] > 0 and b[1] > 0:
            fig.path([point(*a),point(*b)],FINE,2.5)
    for kind,data in (('cifani',CIFANI),('owkes',OWKES),('solar',values)):
        for n,value in data.items():
            symbol(fig,kind,*point(n,value))


def number(value, digits=3):
    if not value:
        return '0'
    if abs(value) >= .001:
        return f'{value:.{digits}g}'.replace('-','−')
    mantissa,power = f'{value:.{digits-1}e}'.split('e')
    exponent = str(int(power)).translate(str.maketrans('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))
    return f'{mantissa} × 10{exponent}'


def results(fig, rows):
    fig.text(585,797,'E    Resolution and time step',20,INK,700)
    fig.text(1178,797,'Δt = 1 / (8N) s',16,NOTE,400,'end')
    columns = (590,730,833,976,1086,1172)
    def line(y,labels,weight):
        for i,(x,label) in enumerate(zip(columns,labels)):
            fig.text(x,y,label,16,INK,weight,'end' if i else 'start')
    line(834,('Device','N','Δt (ms)','E1 (m³)','E2 (%)','Order'),600)
    fig.path([(585,846),(1178,846)],EDGE,1)
    for i,row in enumerate(rows):
        y = 871+i*36
        if i == len(rows)-1:
            fig.path([(585,y-6),(1178,y-6)],LIGHT,34)
        p = row['order']
        line(y,(DEVICE[row['device']],row['n'],f"{1000*row['dt']:.4f}",number(row['E1'],4),
                number(100*row['E2']),f'{p:.2f}'.replace('-','−') if p != '' else '—'),
             600 if i == len(rows)-1 else 400)
        fig.path([(585,y+12),(1178,y+12)],GRID,1)
    y = 871+36*len(rows)
    fig.text(585,y+1,'E1 integrates |C(3 s) − C(0 s)| over the cube.',16,INK)
    fig.text(585,y+26,'E2 divides E1 by the starting water volume. It can exceed 100%.',16,INK)
    fig.text(585,y+51,'Order compares consecutive grids on the same device.',16,INK)
    if rows[-1]['device'] == 'cpu':
        fig.text(585,y+94,'Only the published comparisons extend to 128³ in this chart.',16)


def diagnostics(fig, rows):
    fine = rows[-1]
    fig.path([(42,1160),(1178,1160)],EDGE,1)
    fig.text(42,1197,f"F    Thin sheets at reversal    /    {fine['n']}³",20,INK,700)
    fig.text(42,1230,'Cell mask',16,INK,600)
    fig.text(308,1230,'Components',16,INK,600,'end')
    fig.text(532,1230,'Water below cutoff',16,INK,600,'end')
    fig.path([(42,1241),(532,1241)],EDGE,1)
    for j,k in enumerate(('20','50')):
        y = 1266+34*j
        fig.text(42,y,f'C ≥ 0.{k}',16,INK)
        fig.text(308,y,f"{fine['mid_components'+k]:,}",16,INK,400,'end')
        fig.text(532,y,f"{100*fine['mid_below'+k]:.2f}%",16,INK,400,'end')
        fig.path([(42,y+11),(532,y+11)],GRID,1)
    fig.text(42,1338,'Counts use face-connected cells across the full cube.',16)
    fig.text(42,1362,'Thin sheets can disappear as the cutoff rises.',16)
    fig.text(42,1386,'Counts alone cannot establish physical breakup.',16)
    title = 'Volume and repeatability' if fine['device'] == 'gpu' else 'Volume history'
    fig.text(585,1197,'G    '+title,20,INK,700)
    fig.text(585,1230,'Peak relative volume drift across grids and 97 samples per run',16,INK,600)
    fig.path([(585,1241),(1178,1241)],EDGE,1)
    for j,device in enumerate(dict.fromkeys(r['device'] for r in rows)):
        subset = [r for r in rows if r['device'] == device]
        y = 1266+34*j
        fig.text(585,y,f"{DEVICE[device]} {subset[0]['precision']}",16,INK)
        fig.text(1178,y,number(max(r['peak_drift'] for r in subset)),16,INK,600,'end')
        fig.path([(585,y+11),(1178,y+11)],GRID,1)
    if fine['device'] == 'gpu':
        repeat = rows[1]
        fig.text(585,1338,'32³ CPU–Metal comparison at 1.5 s and 3 s',16,INK,600)
        fig.text(585,1362,'Integrated absolute fraction difference divided by analytic sphere volume',16)
        fig.text(585,1386,f"At reversal    {number(repeat['cpu_mid'])}        At return    {number(repeat['cpu_final'])}",16,INK)
    else:
        fig.text(585,1318,'This batch includes CPU double only.',16,INK,600)
        fig.text(585,1342,'Drift uses the working-precision volume history.',16)
        fig.text(585,1366,'E1 and E2 use saved single-precision fractions.',16)


def figure(rows, planes):
    expected = list(study.design(rows[-1]['device'] == 'gpu')) if rows else None
    check([(r['series'],r['n'],r['device']) for r in rows] == expected, 'unexpected deformation series')
    issues = []
    for row in rows:
        if row['issues']:
            message = f"{DEVICE[row['device']]} {row['n']}³ failed checks for "+row['issues'].replace('_',' ')+'.'
            issues.extend(textwrap.wrap(message,110))
    fig = Figure('Reversing the deformation of a sphere',
                 'A diagonal section shows water at reversal and return. The local error is signed. '
                 'The logarithmic chart and table compare absolute errors over the entire cube.',
                 1471+len(issues)*22)
    maps(fig,rows[-1],planes)
    trend(fig,rows)
    results(fig,rows)
    fig.text(42,1135,'Open symbols give context from Cifani et al. (2016) and Owkes & Desjardins (2014), both Table 4. Algorithms and time steps differ.',16)
    diagnostics(fig,rows)
    fig.path([(42,1410),(1178,1410)],EDGE,1)
    fig.text(42,1440,'SOLAR    /    LeVeque–Enright transport test    /    8 blocks    /    24N steps',16)
    fig.text(1178,1440,'Check failures below' if issues else 'All study checks passed',16,
             COARSE if issues else FINE,600,'end')
    for j,line in enumerate(issues):
        fig.text(42,1466+22*j,line,15,COARSE,600)
    return '\n'.join(fig.parts+['</g></svg>',''])


def water_depth(stream, n):
    """Integral of the cell-average water fraction along z in a unit cube."""
    stream.seek(4*list(FIELDS["lowspeed"]).index("alpha1")*n**3)
    total = [0.]*(n*n)
    for k in range(n):
        layer = array("f")
        layer.fromfile(stream,n*n)
        if sys.byteorder != 'little':
            layer.byteswap()
        check(all(-1e-6 <= v <= 1+1e-6 for v in layer),"invalid water fraction in projection")
        total = [a+b for a,b in zip(total,layer)]
    return [[v/n for v in total[j*n:(j+1)*n]] for j in range(n)]


def projection(folder, row):
    """Show the whole sheet including the regions outside the y = z plane."""
    status = json.loads((folder/"status.json").read_text())
    n = row["n"]
    check(status["frames"] == 9 and status["shape"] == [n]*3, "wrong projection mesh or frames")
    pictures = []
    for i in range(9):
        raw,t,step = frame_info(folder,status,i,FIELDS["lowspeed"])
        check(t == i*study.PERIOD/8 and step == 3*i*n, f"{raw}: wrong frame time or step")
        with raw.open("rb") as stream:
            depth = water_depth(stream,n)
        volume = math.fsum(math.fsum(r) for r in depth)/n**2
        check(abs(volume/study.VOLUME-1)<3e-5, "projection volume mismatch")
        pictures.append((t,depth))
    return depth_figure(row,pictures)


def depth_figure(row,pictures):
    maximum = max(max(r) for _,d in pictures for r in d)
    end = math.ceil(maximum*20)/20
    check(0<end<=1, "depth outside unit cube")
    # Compress the light end of the scale to reveal thin filaments.
    colors = [(end*v,c) for v,c in [(0,"#f2f7f8"),(.06,"#9cded4"),(.22,"#34acb0"),
                                    (.5,"#19798f"),(.75,"#195675"),(1,"#102846")]]
    fig = Figure("Water thickness during a three-dimensional reversal",
                 "The integral of the water fraction along z is shown in the x–y plane at nine output times. "
                 "Images use the same color scale and spatial extent.",1423)
    fig.text(43,88,f"{row['n']}³ cells    /    {DEVICE[row['device']]} {row['precision']}    /    Prescribed velocity    /    Each square spans one metre in x and y",17)
    fig.text(43,152,"Integrated water thickness (m)",18,INK,600)
    ticks = [(i*end/5,f"{i*end/5:g}") for i in range(6)]
    legend(fig,365,137,791,colors,ticks,"depth")
    for index,(t,depth) in enumerate(pictures):
        i,j=index%3,index//3
        x,y=67+382*i,228+386*j
        width=328
        text={0:"Initial sphere",4:"Flow reversal",8:"Return"}.get(index,"")
        fig.text(x,y-13,f"{t:g} s",18,INK,700)
        if text:
            fig.text(x+width,y-13,text,17,FINE,600,"end")
        png=pixels(depth,False,colors)
        fig.parts.append(f'<image x="{x}" y="{y}" width="{width}" height="{width}" '
                         f'style="image-rendering:pixelated" href="data:image/png;base64,{png}"/>')
        fig.path([(x,y),(x+width,y),(x+width,y+width),(x,y+width),(x,y)],EDGE,1)
        for tmark in (0,.5,1):
            tx,ty=x+tmark*width,y+(1-tmark)*width
            fig.path([(x-4,ty),(x,ty)],NOTE,1)
            fig.path([(tx,y+width),(tx,y+width+4)],NOTE,1)
            if i==0:
                fig.text(x-9,ty+5,f"{tmark:g}",14,NOTE,400,"end")
            if j==2:
                fig.text(tx,y+width+21,f"{tmark:g}",14,NOTE,400,"middle")
    fig.text(43,1394,"Each pixel sums all the water along a column. Overlapping layers contribute to the same thickness.",17)
    return "\n".join(fig.parts+["</g></svg>",""])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--read',type=Path,required=True,help='complete deformation run directory')
    parser.add_argument('--out',type=Path,required=True,help='new standalone .svg file')
    parser.add_argument('--projection',type=Path,help='additional new SVG with all nine water thickness projections')
    args = parser.parse_args()
    if args.out.exists() or args.out.suffix.lower() != '.svg':
        parser.error('choose a new .svg output file')
    if args.projection and (args.projection.exists() or args.projection.suffix.lower()!='.svg'
                            or args.projection.resolve()==args.out.resolve()):
        parser.error('choose a distinct new projection file with .svg extension')
    rows, planes = read_batch(args.read.resolve())
    svg = figure(rows,planes)
    if args.projection:
        depth = projection(args.read/rows[-1]["series"],rows[-1])
        args.projection.parent.mkdir(parents=True,exist_ok=True)
        with args.projection.open('x',encoding='utf-8') as out:
            out.write(depth)
        print(args.projection)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    with args.out.open('x',encoding='utf-8') as stream:
        stream.write(svg)
    print(args.out)


if __name__ == '__main__':
    main()
