#!/usr/bin/env python3
"""Advance the 128³ two-fluid capillary sphere through 64 aligned blocks."""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
import sys

if __package__:
    from .provenance import ROOT, SOLAR
    from .spatial import evaluate, invoke, require, write
else:
    from provenance import ROOT, SOLAR
    from spatial import evaluate, invoke, require, write


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,help='new directory for grid, solver output and metrics')
    p.add_argument('--metal',action='store_true',help='run Metal single instead of CPU double')
    p.add_argument('--measure',action='store_true',help='save macOS time -l metrics for the solver process')
    p.add_argument('--summary-only',action='store_true',help='read a batch given by --out')
    args=p.parse_args()
    if args.measure and (sys.platform!='darwin' or args.summary_only):
        p.error('--measure needs a new run on macOS')
    device='gpu' if args.metal else 'cpu'
    stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    base=(args.out or ROOT/'runs/large_drop'/stamp).resolve()
    case=ROOT/'cases/spatial_cube_capillary.json'
    grid=base/'grids/spatial_cube/fine'
    folder=base/device
    if not args.summary_only:
        base.mkdir(parents=True)
        invoke('mesh/bin/box','spatial_cube','fine',base/'grids','--size',1,1,1,'--cells',32,32,32,
               '--blocks',4,4,4,'--side','xmin=SLIP_WALL','--side','xmax=SLIP_WALL',
               '--side','ymin=SLIP_WALL','--side','ymax=SLIP_WALL','--side','zmin=PERIODIC')
        invoke('mesh/bin/check',grid)
        command=[*SOLAR,'--case',case,'--grid',grid,'--out',folder,'--device',device]
        if args.measure:
            with (base/'process.log').open('x') as log:
                subprocess.run(['/usr/bin/time','-l',*command],cwd=ROOT,stderr=log,check=True)
        else:
            invoke(*command)
    state=json.loads((folder/'status.json').read_text())
    result=evaluate(folder,128,'cube','capillary',device,64,case)
    result['passed'] &= state['pressure_misses']==state['viscous_misses']==0
    write(base/('large_drop.csv' if not args.summary_only else 'large_drop_'+stamp+'.csv'),[result])
    require(result['passed'],'large drop missed an acceptance limit')
    print('PASS large_drop',folder,flush=True)


if __name__=='__main__':
    sys.exit(main())
