"""Check saved validation runs against the requested study and bundled fluids."""
import csv
import json
import math
from pathlib import Path
import struct
import sys

ROOT = Path(__file__).resolve().parents[2]
DATABASE = ROOT / 'fluids/data'
SOLAR = (ROOT / 'solver/bin/solar', '--database', DATABASE)
sys.path.insert(0, str(ROOT))
from fluids import api


def _shear_bounds(model):
    low, high = model.get('shear_range') or [0, 1e6]
    return low or min(1e-6,high*.5), high


def _shear_table(fluid, record, temperature, pressure, folder):
    """Reconstruct log-spaced knot positions and check all ordinates and midpoints."""
    def single(value):
        return struct.unpack('f',struct.pack('f',value))[0]

    def require(ok, why):
        if not ok:
            raise ValueError(f"{folder}: {record['id']} shear table {why}")

    table = record.get('shear_table')
    require(isinstance(table,dict), 'missing')
    values = table.get('log_mu')
    require(isinstance(values,list) and len(values)-1 in (32,64,128,256,512,1024,2048,4096),
            'has invalid length')
    low, high = _shear_bounds(fluid.models['viscosity'])
    step = math.log(high/low)/(len(values)-1)
    require(table.get('log_g0')==single(math.log(low)) and table.get('inv_dlog_g')==single(1/step),
            'uses different rate coordinates')
    require(0 <= record.get('table_relative_error', -1) <= .001, 'exceeded tolerance')
    for j, value in enumerate(values):
        expected = math.log(fluid.mu(temperature,pressure,low*math.exp(step*j)))
        require(math.isclose(value,single(expected),abs_tol=2e-7,rel_tol=2e-7),
                f'differs from database at knot {j}')
        if j:
            mid = fluid.mu(temperature,pressure,low*math.exp(step*(j-.5)))
            require(abs(math.exp(.5*(value+values[j-1]))/mid-1) <= .001001,
                    f'fails midpoint tolerance in interval {j-1}')


def _properties(case, status, folder):
    """Compare the resolved SI inputs, including records omitted from case.json."""
    def check(label, actual, expected):
        if not math.isclose(actual, expected, rel_tol=1e-10):
            raise ValueError(f'{folder}: {label} is {actual}, expected {expected}')

    if [f['id'] for f in status['fluids']] != case['fluids']:
        raise ValueError(f'{folder}: fluid order or identity differs from the study')
    if case['mode'] == 'compressible':
        for f in status['fluids']:
            name = f['id']
            eos = case.get('eos', {}).get(name)
            if f['source'] != ('case' if eos else 'database'):
                raise ValueError(f'{folder}: unexpected EOS source for {name}')
            if not eos:
                model = api.load(name, data=DATABASE).eos
                eos = dict(gamma=model.gamma, p_inf=model.p_inf)
            for key in ('gamma', 'p_inf'):
                check(f'{name}.{key}', f[key], eos[key])
        return

    T, p = case['T'], case.get('p_abs', 101325)
    sigma = (next(iter(case['sigma'].values())) if 'sigma' in case
             else api.pair(*case['fluids'], data=DATABASE).sigma(T))
    check('sigma', status['sigma'], sigma)
    for f in status['fluids']:
        name = f['id']
        values = case.get('overrides', {}).get(name, {})
        if 'rho' not in values or 'mu' not in values:
            fluid = api.load(name, data=DATABASE)
        check(f'{name}.rho', f['rho'], values['rho'] if 'rho' in values else fluid.rho(T, p))
        if 'mu' in values:
            model, mu = 'case constant', values['mu']
        else:
            law = fluid.models['viscosity']
            # The driver reports the low-rate endpoint of a shear table.
            rate = _shear_bounds(law)[0] if law['model'] in api.SHEAR else 0.
            model, mu = law['model'], fluid.mu(T, p, rate)
        if f['mu_model'] != model:
            raise ValueError(f'{folder}: unexpected viscosity model for {name}')
        check(f'{name}.mu', f['mu'], mu)
        if model in api.SHEAR:
            _shear_table(fluid, f, T, p, folder)
        elif 'shear_table' in f:
            raise ValueError(f'{folder}: unexpected shear table for {name}')


def checked_run(folder, case, *, device, level, blocks, shape, spacing, x0=0, stretched_lines=None):
    """Verify a full box against uniform spacing or a supplied stretched mesh."""
    status = json.loads((folder / 'status.json').read_text())
    expected = dict(status='complete', name=case['name'], mode=case['mode'],
                    device=device, precision='single' if device == 'gpu' else 'double',
                    geometry=case['grid'], level=level, blocks=blocks, shape=list(shape),
                    cells=math.prod(shape), time=case['t_end'])
    if case['mode'] == 'compressible':
        expected.update(order=case['order'], cfl=case['cfl'])
        output = case.get('output', {})
        if 'centerline_jk' in output or 'centerline_every' in status:
            expected.update(centerline_jk=output.get('centerline_jk', [0, 0]),
                            centerline_every=output.get('centerline_every', 0))
    else:
        expected.update(kind='uniform' if stretched_lines is None else 'stretched',
                        axisymmetric=case.get('axisymmetric', False),
                        transport_only=case.get('transport_only', False), T=case['T'], p_abs=case.get('p_abs', 101325))
    for key, value in expected.items():
        if status.get(key) != value:
            raise ValueError(f'{folder}: status.{key} is {status.get(key)!r}, expected {value!r}')
    archived = json.loads((folder / 'case.json').read_text())
    if archived != case:
        changed = sorted(k for k in set(archived) | set(case)
                         if k not in archived or k not in case or archived[k] != case[k])
        raise ValueError(f'{folder}: archived case differs from study in {", ".join(changed)}')
    axes = json.loads((folder / 'axes.json').read_text())
    widths=(spacing,)*3 if isinstance(spacing,(int,float)) else tuple(spacing)
    if len(widths)!=3 or not all(math.isfinite(h) and h>0 for h in widths):
        raise ValueError('expected positive spacing or three positive axis spacings')
    for axis, n, origin, h in zip('xyz', shape, (x0, 0, 0), widths):
        line = axes[axis]
        expected_line = (stretched_lines[axis] if stretched_lines is not None
                         else [origin + i*h for i in range(n+1)])
        if (len(line) != n + 1 or len(expected_line) != len(line)
                or any(not math.isclose(x, xi, rel_tol=0, abs_tol=h*1e-9)
                       for x, xi in zip(line, expected_line))):
            raise ValueError(f'{folder}: unexpected {axis} coordinates')
    _properties(case, status, folder)
    return status


def full_history(folder, status, dt_max=math.inf):
    """Require a complete low-speed history consistent with the saved budget."""
    with (folder / 'history.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    if (len(rows) != status['steps'] + 1 or float(rows[0]['time']) != 0
            or float(rows[-1]['time']) != status['time']
            or float(rows[0]['volume1']) != status['initial_volume1']
            or float(rows[-1]['balance1']) != status['balance1']
            or max(abs(float(r['balance1'])) for r in rows) != status['max_abs_balance1']):
        raise ValueError(f'{folder}: incomplete history or budget differs from status')
    previous = 0
    tolerance = 1e-13 * status['time']
    for i, row in enumerate(rows):
        t, dt = float(row['time']), float(row['dt'])
        if (int(row['step']) != i or (i and (t <= previous or dt <= 0))
                or dt > dt_max + tolerance or abs(t - previous - dt) > tolerance
                or any(v and not math.isfinite(float(v)) for v in row.values())):
            raise ValueError(f'{folder}: invalid history at step {i}')
        previous = t
    return rows
