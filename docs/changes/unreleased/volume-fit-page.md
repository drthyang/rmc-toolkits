### Volume Fit: the measured and the calculated 3D volume on one map

- New page **Volume Fit**, in the tab row when the run fits 3D diffuse scattering from an HDF5 file. It
  shows the data and what RMCProfile calculated, split along the diagonal, or the data, the calculated volume
  or their difference alone, in the planes HK, HL and KL with a slider for the third index.
- The map has the true angle between the reciprocal axes and equal lengths per 1/Å, and nothing is
  interpolated: one voxel, one parallelogram. Point at a voxel (or tap it) for h, k, l, data, calculated and
  difference. Voxels left out of the fit are grey. Scale, offset and Rw are RMCProfile's own.
- A logarithmic fit is shown as intensity. The page says that RMCProfile fitted the logarithms, so the
  difference on screen is not the one it made small.
- Data stored with exchanged axes, such as a plane [h, l, 1], are read. Tilted planes such as HHL and text
  volumes are not; the page says so.
- The files stay on your machine and are read when the page is opened. The local server hands them over
  through one new read-only address, `/api/volume`, which serves nothing but such a pair.
- Before anything is drawn, the pair is checked against the sums RMCProfile stored, so data changed after the
  run, or files of two runs, are refused. The HDF5 library h5wasm (NIST) is loaded only then; its licence is
  in `licenses/h5wasm.txt`.
