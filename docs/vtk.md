# Open SOLAR fields in ParaView

Run [the converter](../solver/tools/vtk.py) from the SOLAR root with Python 3.9 or newer. It uses the standard library. Supply a completed run containing `status.json`, `axes.json` and paired `fields_*.json` and `fields_*.bin` files. Choose a new output directory for each export.

```sh
python3 solver/tools/vtk.py runs/contact_smoke --out runs/contact-vtk
python3 solver/tools/vtk.py runs/contact_smoke --out runs/contact-sample --frames 0 2 4
```

The examples use a five-frame run. Substitute any completed run and valid frame numbers. The first command exports every snapshot. The second exports three **zero-based snapshot indices**. The converter sorts and deduplicates the indices, preserves each original filename stem and checks that times and solver steps increase. It refuses an existing output directory and removes files it created if conversion fails.

Open `solar.pvd` in the output directory, click **Apply** and use the time controls. For an x–z or r–z plane, look along y. Color by the cell array `alpha1` for the first fluid or `p` for pressure. To move the series, keep the index and its `.vtr` files together. Each index entry uses a relative path and the snapshot time in seconds. [ParaView PVD reader](https://www.paraview.org/paraview-docs/latest/python/paraview.simple.__init__.PVDReader.html)

## Geometry and fields

Each snapshot is a single [VTK XML RectilinearGrid](https://docs.vtk.org/en/latest/vtk_file_formats/vtkxml_file_format.html#rectilineargrid). Coordinates are cell faces in metres with Float64 precision, including nonuniform spacing. The solver stores cells in `variable,k,j,i` order. The converter preserves the linear index `i + nx * (j + ny * k)` and writes cell data directly, without interpolation.

| SOLAR grid | VTK geometry |
| --- | --- |
| 1D tube | Line along x at the midpoints of the single y and z cells |
| Planar x–z | Plane through the midpoint of the single y cell |
| Axisymmetric r–z | Plane at y = 0, with x = r and the axis at x = 0 |
| 3D | All x, y and z faces |

In axisymmetric runs, `u` is radial and `w` is axial. The plane shows a meridional section. To integrate an axisymmetric volume, weight each cell area by `2πr` at its radial midpoint. For a planar volume, recover the original thickness from the y faces in `axes.json`.

| Cell arrays | Meaning | Units |
| --- | --- | --- |
| `alpha1`, `alpha2` | Volume fractions in the fluid order listed in the snapshot JSON | 1 |
| `u`, `v`, `w`, `velocity` | Cell velocity components and the interleaved vector (u, v, w) | m/s |
| `p` | Pressure as saved by the solver | Pa |
| `active` | 1 in fluid cells and 0 in solids | 1 |
| `vtkGhostType` | 0 in fluid cells and 32 in solids | 1 |
| `m1`, `m2`, `rho` | Partial mass densities and total density in compressible runs | kg/m³ |
| `E` | Total energy per unit volume in compressible runs | J/m³ |

The UInt8 ghost flag marks solid cells as hidden. If a reader ignores this flag, threshold the cell array `active` at 1 before evaluating statistics. [VTK ghost cell flags](https://vtk.org/doc/release/7.0/html/vtkDataSetAttributes_8h_source.html)

Every grid includes `TimeValue` in seconds, `Step` and a 0 or 1 `Axisymmetric` flag in field data. [VTK time metadata](https://docs.vtk.org/en/latest/design_documents/IOXMLTimeInFieldData.html)

The original scalars and the velocity vector use Float32. The converter streams each binary array as inline base64 with one little-endian UInt64 byte count followed by the uncompressed payload. [VTK XML data arrays](https://docs.vtk.org/en/latest/vtk_file_formats/vtkxml_file_format.html) and [VTK XML writer](https://raw.githubusercontent.com/Kitware/VTK/master/IO/XML/vtkXMLWriter.cxx)

## Verification

Run `python3 solver/tests/test_vtk.py -v` from the SOLAR root. The [tests](../solver/tests/test_vtk.py) generate temporary fixtures, invoke the CLI, parse the XML, and independently decode the byte counts, coordinates, cell arrays and vectors. They also check frame selection, invalid snapshots and overwrite protection. They require neither a solver build nor ParaView.
