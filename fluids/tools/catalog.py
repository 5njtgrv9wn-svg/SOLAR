#!/usr/bin/env python3
"""Build a self-contained fluid selector or write one still-drop case."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from fluids import api

DATA = ROOT/'fluids/data'
TEMPLATE = ROOT/'cases/drop_roth_m50.json'
RESULTS = ROOT/'docs/results/pair_drop.csv'
PRESSURE = 101325


def temperature(a, b):
    """Closest documented common condition to 25 °C, with no clamping."""
    fluids = [api.load(name,data=DATA) for name in (a,b)]
    pair = api.pair(a,b,data=DATA)
    bounds = [pair.data['surface_tension']['T_range']]
    for f in fluids:
        bounds.extend(f.models[k]['T_range'] for k in ('density','viscosity'))
    lo,hi = max(v[0] for v in bounds),min(v[1] for v in bounds)
    if lo>hi:
        raise ValueError(f'no common temperature for {a} and {b}')
    T = min(hi,max(lo,298.15))
    for f in fluids:
        if not (f.rho(T,PRESSURE)>0 and f.mu(T,PRESSURE,1.)>0) or f.clamped:
            raise ValueError(f'unsupported operating point for {f.id}')
    if not pair.sigma(T)>0 or pair.clamped:
        raise ValueError(f'unsupported operating point for {pair.id}')
    return T


def drop_case(inside, outside):
    """Build a case from the benchmark geometry. All properties come from the database."""
    if tuple(sorted((inside,outside))) not in api.list_pairs(data=DATA):
        raise ValueError('no documented surface tension for this pair')
    case = json.loads(TEMPLATE.read_text())
    case.update(name='pair_'+inside+'__'+outside, fluids=[inside,outside],
                T=temperature(inside,outside), p_abs=PRESSURE)
    case['initial']['background'] = outside
    case['initial']['shapes'][0]['fluid'] = inside
    return case


def properties(key,T):
    fluid=api.load(key,data=DATA)
    rho,mu=fluid.rho(T,PRESSURE),fluid.mu(T,PRESSURE,1.)
    if fluid.clamped or not (math.isfinite(rho+mu) and min(rho,mu)>0):
        raise ValueError(f'{key}: invalid reference state')
    return dict(T=T,rho=rho,mu=mu)


def source(record,model):
    ref=record['sources'][model['source']]
    return dict(citation=ref['citation'],url=ref.get('url',''),
                note=model.get('uncertainty',''),bounds=model['T_range'])


def record(key):
    f=api.load(key,data=DATA)
    density,law=f.models['density'],f.models['viscosity']
    lo=max(density['T_range'][0],law['T_range'][0])
    hi=min(density['T_range'][1],law['T_range'][1])
    T=min(hi,max(lo,298.15))
    sample=properties(key,T)
    shear=law['model'] in api.SHEAR
    if shear:
        g0,g1=law['shear_range']
        xs=[g0*(g1/g0)**(i/80) for i in range(81)]
        curve=[[g,f.mu(T,PRESSURE,g)] for g in xs]
    elif hi>lo:
        # Give the formula only over its declared range. Real liquid water
        # at this pressure also has a phase-stability limit.
        if f.has('vapor_pressure'):
            while hi>lo and f.p_vap(hi)>=PRESSURE:
                hi=max(lo,hi-.1)
        curve=[[lo+i*(hi-lo)/80,f.mu(lo+i*(hi-lo)/80,PRESSURE)] for i in range(81)]
    else:
        curve=[]
    if f.clamped-{'vapor_pressure'}:
        raise ValueError(f'{key}: curve went outside the recorded range')
    return dict(id=key,name=f.name,category=f.data['category'],description=f.data.get('description',''),
                density_model=density['model'],mu_model=law['model'],state=sample,
                density=source(f.data,density),viscosity=source(f.data,law),
                shear=shear,curve=curve)


def comparisons(pairs,path):
    """Attach published CPU and Metal scores only to the matching properties."""
    lookup={(a,b):p for p in pairs for a in p['fluids'] for b in p['fluids'] if a!=b}
    with path.open(newline='',encoding='utf-8') as f:
        for row in csv.DictReader(f):
            a,b=row['inside'],row['outside']
            p=lookup[a,b]
            device=row['device']
            metrics=p.setdefault('checks',{}).setdefault(a,{})
            if (row['nr']!='32' or row['nz']!='64' or device in metrics or
                (device,row['precision']) not in (('cpu','double'),('gpu','single'))):
                raise ValueError(f'{a}/{b}: unexpected or duplicate capillary test')
            expected=dict(T_K=p['T'],sigma=p['sigma'],reference_Pa=2*p['sigma']/.001,
                          rho_inside=p['states'][a]['rho'],rho_outside=p['states'][b]['rho'],
                          mu_inside=p['states'][a]['mu'],mu_outside=p['states'][b]['mu'])
            for key,v in expected.items():
                if not math.isclose(float(row[key]),v,rel_tol=1e-9):
                    raise ValueError(f'{a}/{b}: published {key} differs from the database')
            jump=float(row['jump_Pa'])
            error=abs(jump/expected['reference_Pa']-1)
            if not math.isclose(error,float(row['relative_error']),abs_tol=1e-9):
                raise ValueError(f'{a}/{b}: inconsistent capillary pressure score')
            metrics[device]=dict(jump=jump,error=error,steps=int(row['steps']),passed=row['passed']=='True')
    if any(set(p.get('checks',{}).get(a,{}))!={'cpu','gpu'} for (a,b),p in lookup.items()):
        raise ValueError('incomplete published capillary comparison')


def payload():
    fluids=sorted((record(name) for name in api.list_fluids(data=DATA)),key=lambda x:x['state']['mu'])
    pairs=[]
    for a,b in api.list_pairs(data=DATA):
        T=temperature(a,b)
        interface=api.pair(a,b,data=DATA)
        sigma=interface.sigma(T)
        pairs.append(dict(fluids=[a,b],T=T,sigma=sigma,source=source(interface.data,interface.data['surface_tension']),
                          states={name:properties(name,T) for name in (a,b)},
                          cases={a:drop_case(a,b),b:drop_case(b,a)}))
    if RESULTS.is_file():
        comparisons(pairs,RESULTS)
    return dict(fluids=fluids,pairs=pairs)


def page():
    data=json.dumps(payload(),ensure_ascii=False,allow_nan=False,separators=(',',':'))
    data=data.replace('&',r'\u0026').replace('<',r'\u003c').replace('>',r'\u003e')
    html=Path(__file__).with_name('catalog.html').read_text()
    if html.count('%%SOLAR_DATA%%')!=1:
        raise ValueError('invalid catalog template')
    return html.replace('%%SOLAR_DATA%%',data)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--drop',nargs=2,metavar=('INSIDE','OUTSIDE'),help='write solver JSON instead of HTML')
    p.add_argument('--out',type=Path,required=True,help='new .html file, or .json for --drop')
    a=p.parse_args()
    if a.out.suffix.lower()!=('.json' if a.drop else '.html'):
        p.error('expected .json for --drop and .html for the selector')
    if a.out.exists():
        p.error(f'{a.out} already exists')
    try:
        text=json.dumps(drop_case(*a.drop),indent=2)+'\n' if a.drop else page()
    except (KeyError,ValueError) as e:
        p.error(str(e))
    a.out.parent.mkdir(exist_ok=True,parents=True)
    with a.out.open('x',encoding='utf-8') as f:
        f.write(text)
    print(a.out)


if __name__=='__main__':
    main()
