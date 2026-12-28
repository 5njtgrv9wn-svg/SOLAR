#!/usr/bin/env python3
"""Restart from a frame into a separate directory and compare against uninterrupted runs."""
import argparse
import json
from pathlib import Path
import tempfile

from cli import ROOT, EXE, box, call


def case(name):
    return json.loads((ROOT/'cases'/f'{name}.json').read_text())


def simulate(root, grid, cfg, gpu, check_inputs=False):
    root.mkdir()
    device = 'gpu' if gpu else 'cpu'
    source = root/'case.json'
    source.write_text(json.dumps(cfg))
    prefix = [EXE, '--case', source, '--grid', grid, '--device', device]
    def run(folder,*flags,fail=None):
        call([*prefix, '--out', folder, *flags],fail)
        if not fail:
            return json.loads((folder/'status.json').read_text())

    plain, seed, resumed = [root/d for d in ['plain','paused','continued']]
    ref = run(plain)
    assert ref['status']=='complete' and not (plain/'checkpoint.bin').exists()
    status = run(seed,'--pause-at-frame','1')
    assert status['frames']==2 and status['status']=='paused' and (seed/'checkpoint.bin').is_file()
    # An aborted process may have written later history and partial field files.
    for log in seed.glob('*.csv'):
        with log.open('ab') as stream:
            stream.write(b'broken tail')
    (seed/'fields_000002.bin').write_bytes(b'partial')
    saved = {p.name:p.read_bytes() for p in seed.iterdir()}
    now = run(resumed,'--restart',seed)
    assert saved=={p.name:p.read_bytes() for p in seed.iterdir()}
    assert now.pop('wall_seconds')>0 and ref.pop('wall_seconds')>0
    assert now==ref, {k:(now[k],ref[k]) for k in now if now[k]!=ref[k]}
    assert {p.name for p in resumed.iterdir()}=={p.name for p in plain.iterdir()}|{'checkpoint.bin'}
    for f in plain.iterdir():
        if f.name!='status.json':
            assert (resumed/f.name).read_bytes()==f.read_bytes(),(root.name,f.name)
    # Same-length tampering must not enter an otherwise valid archive.
    for name in ('history.csv','probes.csv','centerline.csv','fields_000001.bin','fields_000000.json'):
        if name not in saved:
            continue
        altered=bytearray(saved[name])
        if name.endswith('.json'):
            # Valid metadata, same parsed values, different serialized bytes.
            altered[altered.index(b' ')]=ord('\t')
        else:
            altered[2]^=1
        (seed/name).write_bytes(altered)
        run(root/('modified-'+name),'--restart',seed,fail='archived checkpoint outputs have changed')
        (seed/name).write_bytes(saved[name])
    print('ok ',device,cfg['name'],status['steps'],'+',ref['steps']-status['steps'],'steps, restart agrees byte-for-byte')
    if not check_inputs:
        return
    again=root/'second-pause'
    twice=run(again,'--restart',seed,'--pause-at-frame','2')
    assert twice['status']=='paused' and twice['frames']==3
    run(root/'twice','--restart',again)
    for f in plain.iterdir():
        if f.name!='status.json':
            assert (root/'twice'/f.name).read_bytes()==f.read_bytes(),f.name
    run(root/'already-done','--restart',resumed,fail='reached t_end')
    run(root/'none','--restart',plain,fail='missing')
    run(root/'bad-index','--pause-at-frame','-1',fail='nonnegative')
    call([*prefix,'--checkpoint','--dry-run'],'cannot create or resume')
    source.write_text(json.dumps(dict(cfg,cfl=.32)))
    run(root/'changed','--restart',seed,fail='checkpoint differs')
    source.write_text(json.dumps(cfg))
    if not gpu:
        run(root/'precision','--restart',seed,'--precision','single',fail='checkpoint differs')
    grid2=box(root/'other',grid.parent.name,'--size 1 2 --cells 16 32 --blocks 1 2')
    call([*prefix[:4],grid2,*prefix[5:],'--out',root/'geometry','--restart',seed],'checkpoint differs')
    # Truncated logs, bit changes and appended bytes must all be detected.
    (seed/'probes.csv').write_bytes(b'')
    run(root/'short-log','--restart',seed,fail='incomplete checkpoint')
    (seed/'probes.csv').write_bytes(saved['probes.csv'])
    bad=bytearray(saved['checkpoint.bin'])
    bad[len(bad)//2]^=1
    (seed/'checkpoint.bin').write_bytes(bad)
    run(root/'flipped','--restart',seed,fail='corrupt checkpoint')
    (seed/'checkpoint.bin').write_bytes(saved['checkpoint.bin']+b'!')
    run(root/'extra','--restart',seed,fail='wrong size')
    (seed/'checkpoint.bin').write_bytes(saved['checkpoint.bin'][:-4])
    run(root/'short','--restart',seed,fail='solar:')
    print('ok  changed case and boundaries, checked payload size, integrity, missing history and invalid options')


def test(work, metal):
    grid=box(work,'tank','--size 1 2 --cells 16 32 --blocks 1 2 --side xmin=SLIP_WALL --side xmax=SLIP_WALL')
    bubble=case('hysing1')
    bubble['t_end']=.031
    bubble['output'].update(every=.009,history_every=2)
    simulate(work/'bubble',grid,bubble,metal,True)
    cube=box(work,'spatial_cube','--size 1 1 1 --cells 12 12 12 --blocks 2 2 2 --side zmin=PERIODIC')
    sphere=case('spatial_cube_capillary')
    sphere['t_end']=.048
    sphere['output']['every']=.011
    simulate(work/'sphere',cube,sphere,metal)
    flow=case('spatial_cube_capillary')
    # Pause at the turnaround, when the stored velocity is essentially zero.
    flow.update(name='reversal',grid='unit_cube',transport_only=True,vortex_period=.1,t_end=.125,dt_max=.01)
    flow['output']=dict(every=.05,history_every=3,probes=[])
    flow['initial']['velocity']=[0,0,0]
    flow['initial']['shapes'][0]['center']=[.35]*3
    solid=box(work,'unit_cube','--size 1 1 1 --cells 12 12 12 --blocks 2 2 2')
    simulate(work/'deformation',solid,flow,metal)
    shock=case('shock_bubble')
    shock['t_end']=.000083
    shock['output'].update(every=.00002,centerline_every=.000007,history_every=3)
    grid=box(work,'shock_bubble','--size .325 .0445 --origin -.175 0 --cells 65 9 --side xmin=OUTFLOW --side xmax=OUTFLOW')
    simulate(work/'shock',grid,shock,metal)
    if not metal:
        liquid=case('guisset')
        tube=box(work,'tube','--size 1 .01 --cells 100 1 --blocks 2 1 --side xmin=OUTFLOW --side xmax=OUTFLOW')
        simulate(work/'liquid',tube,liquid,False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--metal',action='store_true')
    with tempfile.TemporaryDirectory(prefix='solar restart ') as folder:
        test(Path(folder), parser.parse_args().metal)
