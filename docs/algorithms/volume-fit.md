# Volume Fit — algorithm reference

> Part of the [Algorithms and Math Reference](../ALGORITHMS.md). Every step is anchored to the source; if this document and the code disagree, **the code wins**.

The measured 3D scattering volume of a run beside the one RMCProfile fitted to it. So far this is the
reader and the slicing; no page shows them yet. The reader is browser-only, with no Python twin.

Facts marked *measured* were read off small runs of RMCProfile 6.9.0-rc.0 on an invented box; two of
them are the test files in `src/__tests__/fixtures/rmcprofile_volume/`.

## The two files

A `DIFFUSE_SCATTERING3D ::` block that names a data file `x.h5` (or `.hdf5`, `.nx`) makes RMCProfile
write `x_calc.h5` beside it at every save (manual, H.10.6). `pairVolumeFiles()`
([`volumeFiles.js`](../../web_app/frontend/src/volumeFiles.js)) matches whole names within one folder.
A save goes to `x_calc.h5.tmp.…` first and is then renamed (*measured*), so a half-written result has
another name and pairs with nothing. A text volume (`x.dat` with `x_calc.dat`) is named, not read.

`readVolumePair()` ([`workers/volumeReader.js`](../../web_app/frontend/src/workers/volumeReader.js))
uses these fields, all under `/entry/data`:

| Field | File | Use |
|---|---|---|
| `data_values` `[h, k, l]`, `l` fastest | data | the measured volume; exactly 0 means left out of the fit (manual, 2.13) |
| `data_values` | calculated | only its shape: it is the signal **before** scale and offset |
| `accepted_scattering/selected_fitted_signal`, `h` fastest | calculated | what was fitted, scale · calculated + offset |
| `…/selected_fitted_signal_stage` | calculated | must say `POST_AFFINE_SCALE_TIMES_CALCULATED_PLUS_OFFSET` |
| `…/scale`, `offset`, `objective`, `sum_ee` | calculated | returned, and the check below |
| `data_dimension`, `data_corner`, `data_increment_vector`, `data_axes` | both | the grid; the two files must agree to 10⁻⁶ r.l.u. |
| `unit_cell_lengths`, `unit_cell_angles` | both | the cell; the calculated file's, which is the configuration's, is returned |

`/scattering/data/data` is the same calculated volume with its indices reversed, and is not read. Nor
are the Q vectors, the raw intensities, the amplitudes, the radiation and the space group.

## Index order

Voxel $(h, k, l)$ of every array the reader returns is at $i_h + n_h\,(i_k + n_k\,i_l)$, the order of the
fitted record (*measured*: its `q_cartesian` steps along $\mathbf a^*$ from one entry to the next).
`data_values` is stored the other way round and is reordered. The point $i$ of an axis is at
corner + $i$ · step. `data_increment_vector` holds one grid axis per **column**, its rows being $h$, $k$,
$l$ (*measured* on a plane along $[110]$). A grid that does not run along $h$, $k$ and $l$ in that order is
refused. A line or a plane is a grid with axes of one point, whose step means nothing and is given as 0.

## Rw, and the check that the two volumes belong together

$$R_w=\sqrt{\frac{\sum_i (I_i-F_i)^2}{\sum_i I_i^2}}=\sqrt{\frac{\texttt{objective}}{\texttt{sum\_ee}}},\qquad F_i=\text{scale}\cdot C_i+\text{offset},$$

over the voxels with $I_i\ne0$. The block's weight is in neither sum (*measured* with weights 0.1 and 7.5).
The reader returns the stored value, and computes both sums again from the arrays it returns. If one
differs, it refuses: the data changed after the run, or the order is not the one described here. The
tolerance is $\max(10^{-9}, n\,2^{-52})$, relative: sums of $n$ doubles of one sign agree that closely
in any order of adding. On 35 runs, up to 872 000 voxels, with and without smoothing, linear and
logarithmic, with fitted and constant scale, single- and double-precision data, planes and a line, the
sums agreed to the last bit. Not tested: a file written by a GPU run.

## Logarithms

Under `LOGARITHMIC ::` the data are natural logarithms, and so is the calculated signal before scale and
offset. **No field of either file says so.** `isLogarithmicRun()` reads the control file as RMCProfile
does (*measured*: the line needs its `::`, in either case; `LINEAR ::` wins over it in either order;
neither means linear). Without the control file the answer is `null`, not known. An intensity of 0 becomes
$\ln 10^{-300}=-690.8$ before scale and offset (*measured*), so one such voxel can be far below the rest.

## Slices

`sliceVolume()` ([`volumeSlice.js`](../../web_app/frontend/src/volumeSlice.js)) takes the plane HK, HL or
KL at an index of the third axis. Every number is a stored voxel; nothing is interpolated or smoothed. The
difference is data minus calculated. A voxel left out is NaN in data and difference, never 0, and marked;
its calculated value is kept, because RMCProfile calculates it. The two axes of a plane are
**reciprocal** axes, so for HK the angle between them is $\gamma^*$, not $\gamma$:

$$\cos\gamma^*=\frac{\cos\alpha\cos\beta-\cos\gamma}{\sin\alpha\sin\beta}.$$

## Reading in parts

[`volumeFit.js`](../../web_app/frontend/src/volumeFit.js) starts a worker for each read and ends it
afterwards. The worker holds the HDF5 library (h5wasm 0.11.1 with HDF5 2.3.0, 4.8 MB), which is loaded
on the first read and never with the page. It reads the file in blocks of 2²⁰ values.

Measured on an invented pair of 161³ voxels (33 MB and 267 MB), alike in headless Chromium and WebKit, on
the static build and on the local server: 67 MB of the 300 MB were read, in about 0.15 s from a warm disk.
The result takes 71 MB (two arrays of doubles and the marks) and the library's own memory 19 MB. All
processes of the browser together rose by about 155 MB in Chromium and 380 MB in WebKit, which had not
given it back 1.5 s after the read (sampled every 40 ms, so a short peak can be higher).

The reader refuses, in words, instead of drawing: a file that is not HDF5, one that is empty, cut short or
damaged, a layout other than `/entry/data`, a result without the fitted record, two grids or cells that
differ, and a pair whose sums do not agree.
