#!/usr/bin/env python3
"""Black-box tests from mesh creation through fields and conservation budgets."""
import argparse
import array
import csv
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
EXE = ROOT / 'solver/bin/solar'
BOX = ROOT / 'mesh/bin/box'
CHECK = ROOT / 'mesh/bin/check'


def call(args, fail=None):
    env = dict(os.environ)
    env.pop('SOLAR_FLUIDS', None)
    proc = subprocess.run(args, capture_output=True, text=True, env=env, cwd=EXE.parent)
    if fail is None:
        if proc.returncode:
            raise ValueError(f'{args}\n{proc.stdout}\n{proc.stderr}')
    elif proc.returncode == 0 or fail not in proc.stderr:
        raise AssertionError(f'expected failure including {fail!r}, got {proc.stderr!r}')
    return proc.stdout


def box(folder, name, flags):
    call([BOX, name, 'coarse', folder, '--any-count', *flags.split()])
    dest = folder / name / 'coarse'
    call([CHECK, dest])
    return dest


def source(grid, **extra):
    d = dict(name='test', mode='lowspeed', grid=grid.parent.name, fluids=['water', 'air'],
             T=293.15, gravity=[0, 0, 0], t_end=.01, dt_max=.001,
             initial=dict(background='air', shapes=[], velocity=[0, 0, 0], pressure=0),
             output=dict(every=.005, probes=[[.1, 0, .1]]))
    return {**d, **extra}


def snapshot(dest, number, compressible=False):
    info = json.loads((dest / ('fields_%06d.json' % number)).read_text())
    assert info['dtype'] == '<f4' and info['layout'] == 'variable,k,j,i'
    names = ['alpha1', 'alpha2', 'u', 'v', 'w', 'p', 'active']
    if compressible:
        names.extend(['m1', 'm2', 'E', 'rho'])
        assert info['units'][7:] == ['kg/m3', 'kg/m3', 'J/m3', 'kg/m3']
    assert info['variables'] == names
    data = array.array('f')
    data.frombytes((dest / info['file']).read_bytes())
    if sys.byteorder != 'little':
        data.byteswap()
    assert len(data) == math.prod(info['shape'])
    n = len(data) // len(names)
    assert all(math.isfinite(x) for x in data)
    assert max(abs(data[i] + data[n+i] - data[6*n+i]) for i in range(n)) < 1.e-7
    return {name: data[n*i:n*(i+1)] for i, name in enumerate(info['variables'])}


def test(work, metal):
    device = 'gpu' if metal else 'cpu'
    shape = dict(type='sphere', center=[.45, 0, .5], radius=.2, fluid='water')
    case = work / 'input.json'

    def run(grid, d, output=None, fail=None, flags=()):
        case.write_text(json.dumps(d))
        args = [EXE, '--case', case, '--grid', grid, '--device', device, *flags]
        args += ['--out', output] if output else ['--dry-run']
        msg = call(args, fail)
        if fail:
            return
        if not output:
            return json.loads(msg)
        status = json.loads((output / 'status.json').read_text())
        assert status['status'] == 'complete' and status['time'] == d['t_end']
        assert status['alpha_min'] >= -1e-7 and status['alpha_max'] <= 1.0000001
        assert json.loads((output / 'case.json').read_text()) == d
        return status

    grid = box(work, 'tank', '--size 1 1 --cells 32 32 --blocks 2 2 --side xmin=PERIODIC --side zmin=PERIODIC')
    d = source(grid, sigma={'water|air': 0}, initial=dict(background='air', shapes=[shape], velocity=[1, 0, 0], pressure=0),
               t_end=.125, dt_max=.0078125, output=dict(every=.0625, probes=[[.5, 0, .5]], history_every=3))
    s = run(grid, d, work / 'move')
    assert not s['shear_rate_enabled']
    assert not s['startup_projection'] and not s['capillary_startup_projection']
    assert s['frames'] == 3 and s['steps'] == 16 and s['blocks'] == 4
    assert abs(s['initial_volume1']*32 - math.pi*.04) < 1.e-11
    assert s['max_abs_balance1'] < (1.e-8 if metal else 1.e-12)
    last = snapshot(work / 'move', 2)
    assert max(abs(x-1) for x in last['u']) < 1.e-6
    xavg = sum((i%32+.5)*v for i, v in enumerate(last['alpha1']))/sum(last['alpha1'])/32
    assert abs(xavg-.575) < .001
    for name in ('history', 'probes'):
        with (work / 'move' / (name+'.csv')).open() as f:
            data = list(csv.DictReader(f))
        assert [int(r['step']) for r in data] == [0, 3, 6, 8, 9, 12, 15, 16]
    single = box(work, 'unit', '--size 1 1 --cells 32 32 --side xmin=PERIODIC --side zmin=PERIODIC')
    run(single, dict(d, grid='unit'), work / 'one')
    assert (work/'one/fields_000002.bin').read_bytes() == (work/'move/fields_000002.bin').read_bytes()
    print('ok  periodic transport, database properties, output cadence, one vs four blocks')

    trial = source(grid)
    s = run(grid, trial)
    assert s['startup_projection'] and s['capillary_startup_projection']
    assert 995 < s['fluids'][0]['rho'] < 1001 and .071 < s['sigma'] < .074 and 1.1 < s['fluids'][1]['rho'] < 1.3
    s = run(grid, dict(trial, fluids=['silicone_oil_100000','air'], T=298.15, initial=trial['initial']))
    assert 95 < s['fluids'][0]['mu'] < 100
    s = run(grid, dict(trial, fluids=['xanthan_0p3','air'], T=298.15, sigma={'air|xanthan_0p3':0}))
    assert s['shear_rate_enabled']
    assert 4.3 < s['fluids'][0]['mu'] <= 4.51 and s['fluids'][0]['table_relative_error'] < .001
    s = run(grid, dict(trial, T=1))
    assert s['warnings']
    print('ok  air, water, heavy oil, xanthan, shear tables and range reporting')

    opened = box(work, 'channel', '--size 1 1 --cells 32 32 --blocks 2 1 --side xmin=INFLOW --side xmax=OUTFLOW --side zmin=SLIP_WALL --side zmax=SLIP_WALL')
    through = source(opened, sigma={'air|water':0}, overrides={'water':{'mu':0},'air':{'mu':0}},
                     boundaries={'left':{'velocity':[1,0,0], 'fluid':'water'}}, t_end=.125, dt_max=1/128,
                     initial=dict(background='air',shapes=[],velocity=[1,0,0],pressure=0),output=dict(every=.125))
    s = run(opened, through, work/'through')
    assert not s['closed'] and abs(s['net_volume_in1']*32-.125)<1e-6 and s['max_abs_balance1']<1e-7
    with (work/'through/history.csv').open() as f:
        h = list(csv.DictReader(f))[-1]
    assert abs(float(h['volume1'])*32-.125) < 1e-6
    print('ok  integrated inlet volume, pressure outlet and open-domain budget')

    masked = box(work, 'notch', '--size 1 1 --cells 32 32 --solid 0.5:0.75,0:0.5=step')
    rest = source(masked, gravity=[0,0,-9.81], sigma={'air|water':0}, t_end=.001)
    s = run(masked, rest, work/'gravity')
    assert s['startup_projection'] and not s['capillary_startup_projection']
    assert max(abs(x) for x in snapshot(work/'gravity',1)['w']) < 1.e-5
    s = run(masked, dict(rest, overrides={'air':{'mu':0},'water':{'mu':0}}))
    assert not s['startup_projection']
    s = run(masked, source(masked, gravity=[0,0,-1], dt_max=.001, t_end=.001), work/'mask')
    f = snapshot(work/'mask',1)
    assert s['cells'] == 896 and sum(f['active']) == 896
    assert max(abs(x) for x in f['w']) < 1e-5
    stretched = box(work, 'stretch', '--size 1 1 --cells 32 32 --blocks 2 2 --at zmin=0.016')
    s = run(stretched, source(stretched, transport_only=True, vortex_period=.5, t_end=.02,
             initial=dict(background='air',shapes=[shape],velocity=[0,0,0],pressure=0)), work/'vortex')
    assert s['kind']=='stretched' and s['max_abs_balance1']/s['initial_volume1'] < 1e-5
    assert not s['startup_projection']
    axi = box(work, 'axis', '--size 1 1 --cells 16 16 --side xmin=AXIS')
    a = source(axi, axisymmetric=True, initial=dict(background='air', shapes=[dict(shape,center=[0,0,.5])],
              velocity=[0,0,0], pressure=0), t_end=.001)
    s = run(axi,a,work/'axisymmetric')
    assert abs(s['initial_volume1'] - 4*math.pi*.2**3/3) < 1.e-9
    print('ok  masked hydrostatics, stretched vortex and axisymmetric integration')

    run(grid,d,work/'move','new or empty')
    run(grid,dict(d,unknown=True),fail='unknown key')
    run(grid,dict(d,grid='wrong'),fail='geometry differ')
    run(grid,dict(d,fluids=['air','air']),fail='distinct')
    run(grid,dict(trial,fluids=['xanthan_0p3','air'],T=298.15),fail='pair')
    run(grid,dict(d, cfl=.51),fail='cfl')
    run(grid,dict(d, boundaries={'typo':{}}),fail='unknown boundary')
    run(grid,dict(d,output={'every':.5,'probes':[[2,0,1]]}),fail='outside grid')
    run(grid,dict(d,max_steps=1),work/'failed','max_steps')
    assert json.loads((work/'failed/status.json').read_text())['status']=='failed'
    run(axi,dict(a,axisymmetric=False),fail='AXIS')
    run(opened,dict(through,initial=trial['initial']),fail='divergence free')
    if metal:
        run(grid,d,fail='single precision',flags=['--precision','double'])
    # Every corrupted copy lives only within this test's temporary work folder.
    corrupt = work/'bad'/'tank'/'coarse'
    shutil.copytree(grid,corrupt)
    path = corrupt/'grid.nmf'
    path.write_text(path.read_text().replace('ONE_TO_ONE','WALL',1))
    run(corrupt,d,fail='solar:')
    with (corrupt/'grid.x').open('ab') as f:
        f.write(b'!')
    run(corrupt,d,fail='PLOT3D')
    print('ok  negative inputs, incomplete run, no output overwrite and corrupt grids')

    # Two ideal gases from the database. A moving material contact must not
    # generate an acoustic pulse when velocity and pressure are uniform.
    gas = json.loads((ROOT/'cases/contact.json').read_text())
    del gas['eos']
    gas['initial']['regions'][0]['state']['m1'] = .164
    gas.update(grid='tank', fluids=['helium','air'], t_end=5.e-5,
               output=dict(every=2.5e-5, probes=[[.5, 0, .1]], centerline_every=1.25e-5))
    cfg = run(grid,gas)
    assert [f['source'] for f in cfg['fluids']]==['database','database']
    assert abs(cfg['fluids'][0]['gamma'] - 5/3)<1.e-12 and cfg['fluids'][1]['gamma']==1.4
    for prec in (['single'] if metal else ['double','single']):
        out = work/('helium contact '+prec)
        s = run(grid,gas,out,flags=['--precision',prec,'--database',ROOT/'fluids/data'])
        assert s['frames']==3 and s['device']==device and s['precision']==prec
        assert s['min_pressure']>101324 and s['repair_patches']==0 and s['retries']==0
        assert s['shape']==[32,1,32] and s['blocks']==4
        d = snapshot(out,2,True)
        for key in ('mass1','mass2','energy','momentum_x'):
            b = s['budgets'][key]
            assert b['inflow']==0
            assert b['max_abs_balance']/abs(b['initial']) < (1.e-6 if prec=='single' else 1.e-12)
        assert max(abs(x-101325) for x in d['p']) < 1
        assert max(abs(x-10) for x in d['u']) < .001
        assert max(abs(m+n-rho) for m,n,rho in zip(d['m1'],d['m2'],d['rho'])) < 2.e-7
        assert min(d['alpha1'])==0 and max(d['alpha1'])==1
        with (out/'centerline.csv').open() as f:
            line = list(csv.DictReader(f))
        assert len(line)==5*32 and float(line[-1]['time'])==gas['t_end']
        with (out/'probes.csv').open() as f:
            probes = list(csv.DictReader(f))
        assert all(abs(float(row['p'])-101325)<1 for row in probes)
        assert len(probes)==s['steps']+1
    print('ok  database EOS, moving gas contact, absolute pressure, cell energy, budgets and output cadence')

    # E and kinetic energy both round to 50001252 when the kernel
    # evaluates this uniform gas in float32. There is no acoustic speed.
    fast = dict(gas['initial']['background'],m2=1.,velocity=[10000.125,0,0],pressure=.5)
    extreme = dict(gas,initial=dict(background=fast,regions=[]),t_end=1.e-7)
    for out in (None,work/'rounded-pressure'):
        run(grid,extreme,out,fail='cell (0,0,0) in single precision',flags=['--precision','single'])
    # Here the single-precision kernel recovers positive pressure but
    # the double precision wave-rate estimate on the stored state does not.
    rounded = dict(fast,m2=1.204,velocity=[6946,0,0],pressure=1.)
    rate_case = dict(extreme,initial=dict(background=rounded,regions=[]))
    for out in (None,work/'rounded-wave-rate'):
        run(grid,rate_case,out,fail='cell (0,0,0) in single precision',flags=['--precision','single'])
    if not metal:
        run(grid,rate_case)
        run(grid,extreme)
        precise=run(grid,extreme,work/'high-speed-double')
        assert abs(precise['min_pressure']-.5)<1.e-6 and precise['retries']==0
        # When absolute coordinates are large, the first cell differs
        # slightly from the nominal HLLC width. Use the latter for budgets.
        shifted=box(work,'translated','--size .3 .3 .3 --cells 3 3 3 --origin 1000000 1000000 1000000 '
                    '--side xmin=OUTFLOW --side xmax=OUTFLOW')
        region=gas['initial']['regions'][0]
        sub=dict(region,shape=dict(region['shape'],point=[1000000.15,1000000.,1000000.]))
        setup=dict(gas,grid='translated',initial=dict(gas['initial'],regions=[sub]),output=dict(every=gas['t_end']))
        report=run(shifted,setup,work/'translated-run')
        mass=report['budgets']['mass1']
        assert mass['inflow']>1.e-6 and mass['max_abs_balance']<1.e-11*mass['inflow'],mass
    print('ok  dry run and initialization reject loss of internal energy at target precision')

    volume=box(work,'volume','--size 1 .75 .75 --cells 8 6 6 --blocks 2 2 2')
    sphere=dict(type='sphere',center=[.5,.3125,.4375],radius=.19)
    slab=dict(gas,grid='volume',initial=dict(background=dict(gas['initial']['background'],velocity=[0,0,0]),
              regions=[dict(shape=sphere,state=dict(gas['initial']['regions'][0]['state'],velocity=[0,0,0]))]),
              output=dict(every=gas['t_end'],centerline_every=gas['t_end']/2,centerline_jk=[2,3]))
    dest=work/'centerline3d'
    line_status=run(volume,slab,dest)
    assert line_status['centerline_jk']==[2,3]
    with (dest/'centerline.csv').open() as f:
        samples=list(csv.DictReader(f))
    assert len(samples)==24 and float(samples[-1]['time'])==gas['t_end']
    assert float(samples[3]['alpha1'])>.99 and float(samples[0]['alpha1'])==0
    for frame in (0,1):
        state=snapshot(dest,frame,True)
        for i in range(8):
            k=i+8*(2+6*3)
            row=samples[16*frame+i]
            assert abs(float(row['alpha1'])-state['alpha1'][k])<1e-6
            assert abs(float(row['p'])-state['p'][k])<.05
    for bad in ([-1,0],[6,0],[0,6],[1,1.5],[3],None):
        run(volume,dict(slab,output=dict(slab['output'],centerline_jk=bad)),fail='centerline_jk')
    run(volume,dict(slab,output=dict(every=gas['t_end'],centerline_jk=[0,0])),fail='centerline_every')
    print('ok  time-sampled pressure and fraction match the selected 3D line')

    liquid = json.loads((ROOT/'cases/contact.json').read_text())
    liquid['grid']='tank'
    run(grid,liquid,fail='CPU double',flags=['--precision','single'])
    del liquid['eos']
    run(grid,liquid,fail='supply a documented')
    run(grid,dict(gas,axisymmetric=True),fail='unknown key')
    run(axi,dict(gas,grid='axis'),fail='AXIS')
    run(stretched,dict(gas,grid='stretch'),fail='uniform spacing')
    run(masked,dict(gas,grid='notch'),fail='full box')
    run(opened,dict(gas,grid='channel'),fail='specify inflow')
    run(grid,dict(gas,order=3),fail='order')
    run(grid,dict(gas,fluids=['air','air']),fail='distinct')
    run(grid,dict(gas,eos={'argon':{}}),fail='unknown key')
    run(grid,dict(gas,eos={'helium':dict(gamma=.5,p_inf=0)}),fail='invalid gamma')
    for key,value,reason in [('pressure',0,'positive absolute'),('m2',0,'positive absolute'),
                             ('alpha1',.25,'absent phases'),('velocity',[10,11,0],'out of the solved plane')]:
        state = dict(gas['initial']['background'],**{key:value})
        run(grid,dict(gas,initial=dict(background=state,regions=[])),fail=reason)
    run(grid,dict(gas,max_steps=1),work/'failed-gas','max_steps')
    assert json.loads((work/'failed-gas/status.json').read_text())['status']=='failed'
    print('ok  rejected invalid EOS, unsupported grids and inadmissible phase or boundary states')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--metal', action='store_true')
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='solar-cli-') as folder:
        test(Path(folder),args.metal)
