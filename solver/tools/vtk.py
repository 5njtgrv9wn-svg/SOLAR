#!/usr/bin/env python3
"""Export completed SOLAR snapshots as rectilinear VTK grids and a ParaView series."""
import argparse
import base64
from contextlib import ExitStack
import math
from pathlib import Path
import struct
import xml.etree.ElementTree as ET


if __package__:
    from .snapshots import COMMON, FIELDS, check, coordinates, frame_info, read_json
else:
    from snapshots import COMMON, FIELDS, check, coordinates, frame_info, read_json

BLOCK = 65536


def blocks(reader, n, index):
    # Separate iterators share the file when interleaving the three velocity planes.
    for start in range(0, n, BLOCK):
        reader.seek(4 * (index * n + start))
        size = 4 * min(n - start, BLOCK)
        data = reader.read(size)
        check(len(data) == size, 'truncated snapshot')
        yield data


def scalars(reader, n, index, name):
    for data in blocks(reader, n, index):
        check(all(math.isfinite(x) for x, in struct.iter_unpack('<f', data)),
              f'nonfinite values in {name}')
        yield data


def velocity(reader, n):
    planes = [blocks(reader, n, list(COMMON).index(key)) for key in 'uvw']
    for components in zip(*planes):
        # Copy whole four-byte words without changing float bits or byte order.
        data = bytearray(3 * len(components[0]))
        words = memoryview(data).cast('I')
        for d, plane in enumerate(components):
            words[d::3] = memoryview(plane).cast('I')
        yield data


def ghost_cells(reader, n, active_count):
    count = 0
    for data in blocks(reader, n, list(COMMON).index('active')):
        ghosts = bytearray()
        for x, in struct.iter_unpack('<f', data):
            check(x in (0, 1), 'invalid active mask')
            ghosts.append(0 if x else 32)  # vtkDataSetAttributes::HIDDENCELL
        count += ghosts.count(0)
        yield ghosts
    check(count == active_count, 'active mask disagrees with cell count')


def binary(out, name, kind, size, chunks, components=1):
    out.write((f'    <DataArray Name="{name}" type="{kind}" NumberOfComponents="{components}" '
               'format="binary">').encode('ascii'))
    # The byte count and payload share a single base64 stream. Pad only at the end.
    tail = struct.pack('<Q', size)
    for chunk in chunks:
        data = tail + chunk
        end = len(data) - len(data) % 3
        out.write(base64.b64encode(data[:end]))
        tail = data[end:]
    out.write(base64.b64encode(tail) + b'</DataArray>\n')


def grid(out, raw, t, step, status, fields, axes):
    extent = ' '.join(f'0 {len(line)-1}' for line in axes)
    axisymmetric = int(status.get('axisymmetric', False))
    out.write(f'''<?xml version="1.0"?>
<VTKFile type="RectilinearGrid" version="1.0" byte_order="LittleEndian" header_type="UInt64">
 <RectilinearGrid WholeExtent="{extent}">
  <FieldData>
   <DataArray Name="TimeValue" type="Float64" NumberOfTuples="1" format="ascii">{t}</DataArray>
   <DataArray Name="Step" type="Int64" NumberOfTuples="1" format="ascii">{step}</DataArray>
   <DataArray Name="Axisymmetric" type="UInt8" NumberOfTuples="1" format="ascii">{axisymmetric}</DataArray>
  </FieldData>
  <Piece Extent="{extent}">
   <PointData/>
   <CellData Scalars="alpha1" Vectors="velocity">
'''.encode('ascii'))
    n = math.prod(status['shape'])
    with raw.open('rb') as reader:
        for index, name in enumerate(fields):
            binary(out, name, 'Float32', 4*n, scalars(reader, n, index, name))
        binary(out, 'velocity', 'Float32', 12*n, velocity(reader, n), 3)
        binary(out, 'vtkGhostType', 'UInt8', n, ghost_cells(reader, n, status['cells']))
    out.write(b'   </CellData>\n   <Coordinates>\n')
    for key, line in zip('xyz', axes):
        coords = struct.pack(f'<{len(line)}d', *line)
        binary(out, key, 'Float64', len(coords), [coords])
    out.write(b'   </Coordinates>\n  </Piece>\n </RectilinearGrid>\n</VTKFile>\n')


def convert(folder, out, frames=None):
    status = read_json(folder / 'status.json')
    check(status['status'] == 'complete', 'select a completed SOLAR run')
    check(status['mode'] in FIELDS, 'unsupported solver mode')
    fields = FIELDS[status['mode']]
    axes = coordinates(folder, status)
    count = status['frames']
    check(type(count) is int and count > 0, 'no snapshots')
    indices = range(count) if frames is None else sorted(set(frames))
    check(indices and 0 <= indices[0] and indices[-1] < count, 'frame index outside this run')
    series = ET.Element('VTKFile', type='Collection', version='0.1', byte_order='LittleEndian')
    collection = ET.SubElement(series, 'Collection')
    last_time = last_step = -1
    with ExitStack() as rollback:
        out.mkdir(parents=True)
        rollback.callback(out.rmdir)
        for index in indices:
            raw, t, step = frame_info(folder, status, index, fields)
            check(t > last_time and step > last_step, f'non-increasing time or step at frame {index}')
            last_time, last_step = t, step
            target = out / raw.with_suffix('.vtr').name
            with target.open('xb') as stream:
                rollback.callback(target.unlink)
                grid(stream, raw, t, step, status, fields, axes)
            ET.SubElement(collection, 'DataSet', timestep=str(t), group='', part='0', file=target.name)
        path = out / 'solar.pvd'
        with path.open('xb') as stream:
            rollback.callback(path.unlink)
            ET.indent(series)
            ET.ElementTree(series).write(stream, encoding='utf-8', xml_declaration=True)
        rollback.pop_all()
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path, help='completed SOLAR run directory')
    parser.add_argument('--out', type=Path, required=True, help='new directory for .vtr and .pvd files')
    parser.add_argument('--frames', nargs='+', type=int, help='zero-based snapshot indices, default all')
    args = parser.parse_args()
    try:
        print(convert(args.folder, args.out, args.frames))
    except FileExistsError:
        parser.error('choose a new output directory')
    except (OSError, ValueError, KeyError, TypeError, OverflowError) as error:
        parser.error(f'cannot export SOLAR data ({error})')


if __name__ == '__main__':
    main()
