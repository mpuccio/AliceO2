# ALICE 3 geometry selection

GTRK defaults to `--trk-geometry legacy`, the four-petal VD. Select
`--trk-geometry cad` for the geometry exported from the CAD IRIS.
The saved clusters, aligned geometry, topology dictionaries and material
lookup table must describe the same production. The option is available
with both `--detector trk` and `--detector trktof` on the reconstruction and
study workflows and the tracking bench.

Check the geometry and generate the material table with the same option.

```sh
o2-gtrk-import-geometry -d TRKFT3 --trk-geometry cad -g sgn_geometry-aligned.root
o2-gtrk-build-matlut -d TRKFT3 --trk-geometry cad -g sgn_geometry-aligned.root -o cad-matlut.root
```

The TRK/FT3 workflow reads the matching material table from
`TRK/Param/MatLUT`. Use `TRKFT3TOF` when building the table for a setup with
IOTOF, and serve the result as `TRK/Param/MatLUTTOF`. Keep separate
conditions snapshots for the two geometries.
