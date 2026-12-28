"""SOLAR field schemas and metadata checks shared by both exporters."""
import json
import math


COMMON = dict(alpha1='1', alpha2='1', u='m/s', v='m/s', w='m/s', p='Pa', active='1')
FIELDS = {'lowspeed': COMMON,
          'compressible': dict(COMMON, m1='kg/m3', m2='kg/m3', E='J/m3', rho='kg/m3')}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def read_json(path):
    data = json.loads(path.read_text(encoding='utf-8'))
    check(isinstance(data, dict), f'invalid {path.name}')
    return data


def finite(value):
    return type(value) in (int, float) and math.isfinite(value)


def coordinates(folder, status, collapse=True):
    shape = status['shape']
    check(len(shape) == 3 and all(type(n) is int and n > 0 for n in shape), 'invalid shape')
    check(type(status['frames']) is int and status['frames']>0, 'no snapshots')
    axes = read_json(folder / 'axes.json')
    for key, n in zip('xyz', shape):
        line = axes[key]
        check(len(line) == n+1 and all(map(finite, line))
              and all(a < b for a, b in zip(line, line[1:])), f'invalid {key} axis')
        if n == 1 and collapse:
            axes[key] = [0.5 * line[0] + 0.5 * line[1]]
    if status.get('axisymmetric', False):
        check(shape[1] == 1 and axes['x'][0] >= 0, 'invalid r-z grid')
        if collapse:
            axes['y'] = [0.0]  # The radius is measured from the z axis.
    return [axes[key] for key in 'xyz']


def frame_info(folder, status, index, fields):
    path = folder / f'fields_{index:06d}.json'
    md = read_json(path)
    raw = path.with_suffix('.bin')
    check(md['file'] == raw.name and md['axes'] == 'axes.json'
          and md['dtype'] == '<f4' and md['layout'] == 'variable,k,j,i'
          and md['shape'] == [len(fields), *reversed(status['shape'])]
          and md['variables'] == list(fields) and md['units'] == list(fields.values())
          and md['fluids'] == [fluid['id'] for fluid in status['fluids']],
          f'incompatible snapshot metadata in {path.name}')
    check(raw.stat().st_size == 4 * math.prod(md['shape']), f'wrong byte count in {raw.name}')
    t, step = md['time'], md['step']
    check(finite(t) and t >= 0 and type(step) is int and 0 <= step < 2**63,
          f'invalid time or step in {path.name}')
    if index == status['frames'] - 1:
        check((t, step) == (status['time'], status['steps']), 'last frame disagrees with status')
    return raw, t, step
