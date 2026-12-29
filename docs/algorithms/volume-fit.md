# Volume Fit — algorithm reference

> Part of the [Algorithms and Math Reference](../ALGORITHMS.md). Every step is anchored to the source; if this document and the code disagree, **the code wins**.

The measured 3D scattering volume of a run beside the one RMCProfile fitted to it: finding the two files,
reading them, and the page that draws them slice by slice
([`VolumeFitPage.jsx`](../../web_app/frontend/src/components/VolumeFitPage.jsx)). The engine is
browser-only, with no Python twin; the local server only hands the files over.

Facts marked *measured* were read off small runs of RMCProfile 6.9.0-rc.0 on an invented box; three of
them are the test files in `src/__tests__/fixtures/rmcprofile_volume/`.

## The two files

A `DIFFUSE_SCATTERING3D ::` block that names a data file `x.h5` (or `.hdf5`, `.nx`) makes RMCProfile
write `x_calc.h5` beside it at every save (manual, H.10.6). `pairVolumeFiles()`
([`volumeFiles.js`](../../web_app/frontend/src/volumeFiles.js)) matches whole names within one folder.
A save goes to `x_calc.h5.tmp.…` first and is then renamed (*measured*), so a half-written result has
another name and pairs with nothing. A text volume (`x.dat` with `x_calc.dat`) is named, not read.

### Which volumes a run has

`runVolumes()` ([`volumeRun.js`](../../web_app/frontend/src/volumeRun.js)) goes by the control file, `<stem>.dat`
beside the open model: every `> FILENAME ::` of a `DIFFUSE_SCATTERING3D ::` block, in its order, relative to
the folder of the control file, so also in a subfolder or above it. `controlVolumes()` reads the lines as
RMCProfile does (*measured* on 27 control files: capitals do not matter, `%%` starts a comment, a comment or an
empty line does not end a block, a name may hold spaces, quotes are not taken). A `\` in a name, as Windows
writes it, is always read as `/`, also on macOS and Linux (not measured). Only if the control file
names no volume, or is not there, do the pairs in the model's own folder count, and then nothing says whether
their values are logarithms.

The page has a tab when the run has such a volume, also before RMCProfile has written the first
`_calc.h5`; the page then says which file it did not find and where it looked. Nothing of a volume is read
before the page is opened. Another run ends a read under way and lets the memory go.

- **A folder picked in the browser** comes with all its subfolders. A name that differs from the one in the
  control file in capitals alone counts if it is the only such one, for on such a disk RMCProfile opened it.
- **The local server** has one read-only route, `GET /api/volume` ([REFERENCE.md](../REFERENCE.md)): the
  control file with the names in the folder, and the bytes of one file of a pair. Everything else is
  refused. On macOS and Linux a path, its links resolved and found inside the data folders, is opened from
  there down one folder at a time without following a link, for the names as for the files, so a link put
  in its place meanwhile is refused. Windows does not offer that: there the opened file is compared with a
  second look at the path, which someone who can write in the folder could deceive by swapping a link twice
  at the right moments.

`readVolumePair()` ([`workers/volumeReader.js`](../../web_app/frontend/src/workers/volumeReader.js))
uses these fields, all under `/entry/data`:

| Field | File | Use | Checked |
|---|---|---|---|
| `data_values`, usually `[h, k, l]`, the last index fastest | data | the measured volume; exactly 0 means left out of the fit (manual, 2.13) | the sum of its squares is `sum_ee` |
| `data_values` | calculated | the signal **before** scale and offset; not returned | against the fitted record, voxel by voxel |
| `accepted_scattering/selected_fitted_signal`, the first index fastest | calculated | what was fitted, scale · calculated + offset | at every voxel against `data_values`; its misfit is `objective` |
| `…/selected_fitted_signal_stage` | calculated | says what the record holds | must be `POST_AFFINE_SCALE_TIMES_CALCULATED_PLUS_OFFSET` |
| `…/scale`, `…/offset` | calculated | returned | through the fitted record, as above |
| `…/objective`, `…/sum_ee` | calculated | $R_w$ | against the sums over the two volumes |
| `data_dimension` | both | the size of the grid | against the shape of `data_values` |
| `data_corner`, `data_increment_vector` | both | the places of the grid points | first and last point of the two files agree to 10⁻⁶ r.l.u. and to 1/1000 of a step |
| `data_axes`, may be absent | both | which of $h$, $k$, $l$ each grid axis follows | must name the direction of the steps on every axis with more than one point |
| `unit_cell_lengths`, `unit_cell_angles` | both | the calculated file's is returned, which is the configuration's | a cell that can exist; the two agree to 1 % and 2°, a little wider than RMCProfile's own limit |

A failed read of any of them is a refusal.

`/scattering/data/data` is the same calculated volume with its indices reversed, and is not read. Nor
are the Q vectors, the raw intensities, the amplitudes, the radiation and the space group.

## Index order

Voxel $(h, k, l)$ of every array the reader returns is at $i_h + n_h\,(i_k + n_k\,i_l)$, whatever the order in
the files. The point $i$ of an axis is at corner + $i$ · step. `data_increment_vector` holds one grid axis
per **column**, its rows being $h$, $k$, $l$ (*measured* on a plane along $[110]$); `data_corner` is by $h$,
$k$, $l$ too.

The three stored indices may run along $h$, $k$ and $l$ in any order: a plane HL can be `[h, 1, l]`,
`[h, l, 1]`, `[l, h, 1]` and so on. RMCProfile takes all of them (*measured* on 15 planes, every order of
HK, HL and KL but the usual one, and on the five other orders of a volume). It writes `data_values` of
the result in the order of the data, and the fitted record as one list with the **first stored index
fastest** (*measured* in each: its `q_cartesian` is the Q of corner + steps, to 10⁻¹⁰ r.l.u.). The reader
finds the direction of each stored index from its step and puts the values where $h$, $k$, $l$ say. An index
with one point has no step (RMCProfile leaves rounding noise there); it stands for the axis that is left,
and its step is given as 0. RMCProfile goes by the steps even where `data_axes` of the data file say
something else (*measured*); the reader refuses such a file, which contradicts itself. A tilted grid, along
$[110]$ for example, is refused.

## Rw, and the checks that the two files are consistent

$$R_w=\sqrt{\frac{\sum_i (I_i-F_i)^2}{\sum_i I_i^2}}=\sqrt{\frac{\texttt{objective}}{\texttt{sum\_ee}}},\qquad F_i=\text{scale}\cdot C_i+\text{offset},$$

over the voxels with $I_i\ne0$. The block's weight is in neither sum (*measured* with weights 0.1 and 7.5).
RMCProfile stores the two sums, not $R_w$; the reader returns the square root of their ratio. It refuses a pair that fails one
of three checks:

1. **The data are the ones fitted**: the sum of their squares is `sum_ee`, to $(n+8)\,2^{-52}$ relative. Sums
   of $n$ doubles of one sign agree about that closely in any order of adding.
2. **The fitted record is what the file says**: at every voxel, left out or not, it is scale · `data_values`
   + offset, to $2^{-51}(|\text{scale}\cdot C|+|\text{offset}|)$, the rounding of the two operations. This finds a
   damaged value, scale or offset, and a record in another order than the one above.
3. **The misfit is the stored one**: `objective`, to $\max(10^{-12}, (n+8)\,2^{-52})$ relative.

They show that the files are consistent, not that they must belong together: the sums alone do not see an
exchange of voxels that leaves both the same, nor a change smaller than their tolerance, which one very large
voxel can hide. On 38 runs, up to 872 000 voxels, with and without smoothing, linear and logarithmic, with
fitted and constant scale, single- and double-precision data, planes and a line, all three held to the last
bit. Not tested: a file written by a GPU run.

## Logarithms

Under `LOGARITHMIC ::` the data are natural logarithms, and so is the calculated signal before scale and
offset. **No field of either file says so.** `isLogarithmicRun()` reads the control file by the rules
RMCProfile follows (*measured* on 84 control files): `%%` starts a comment, and nothing else does; the
keyword is all that stands before the first `::` of its line, in either case and without the blanks around
it (space, tab, vertical tab, form feed, carriage return), so a `>` line of a block is not one. A
byte-order mark is no blank: it makes the first word of the file another one, so `readControlText()` keeps
it, which `File.text()` does not; `END ::` ends the file, and what follows is not read; `LOG ::` is the same as `LOGARITHMIC ::`;
`LINEAR ::` wins over both in either order; neither means linear. Without the control file the answer is
`null`, not known. An intensity of 0 becomes
$\ln 10^{-300}=-690.8$ before scale and offset (*measured*), so one such voxel can be far below the rest.

### Shown as intensity

A logarithmic run is shown as intensity (the owner's decision, 2026-12-24): `sliceVolume()` with `exponential`
gives $e^{I_i}$, $e^{F_i}$ and the difference of these two, not of the logarithms. So the difference on
screen is not the one RMCProfile made small, and the page says so; $R_w$, scale and offset stay
RMCProfile's own and are labelled as those of the logarithms.

- Whether a voxel was left out is decided on the stored value, exactly 0, before the exponential: it never
  becomes $e^0=1$.
- A value the exponential cannot hold (above $\ln$ of the largest double, 709.8) has a colour of its own and is counted in
  the legend, on each side of the split for itself. It is never drawn as the top colour.
- A calculated zero comes out as the very small number it is.
- Without a control file the values are shown as stored, with a line that says so and a switch, "Values are
  logarithms", off at first.

## Slices

`sliceVolume()` ([`volumeSlice.js`](../../web_app/frontend/src/volumeSlice.js)) takes the plane HK, HL or
KL at an index of the third axis. Every number is a stored voxel; nothing is interpolated or smoothed. The
difference is data minus calculated. A voxel left out is NaN in data and difference, never 0, and marked;
its calculated value is kept, because RMCProfile calculates it. The two axes of a plane are
**reciprocal** axes, so for HK the angle between them is $\gamma^*$, not $\gamma$:

$$\cos\gamma^*=\frac{\cos\alpha\cos\beta-\cos\gamma}{\sin\alpha\sin\beta}.$$

## The map

[`volumeMap.js`](../../web_app/frontend/src/volumeMap.js) draws a slice with the first axis to the right and the
second upwards at the angle above. One r.l.u. is as long as $a^*$, $b^*$ or $c^*$, so that distances are
those in 1/Å in every direction:

$$a^*=\frac{\sin\alpha}{a\sqrt{1-\cos^2\alpha-\cos^2\beta-\cos^2\gamma+2\cos\alpha\cos\beta\cos\gamma}}.$$

A voxel reaches half a step to each side of its point and is one parallelogram in one colour. `pixelMap()` gives
the voxel of every pixel of the canvas, by the centre of the pixel; the canvas is painted from this list, and
the numbers under the pointer are looked up in the same list. The canvas has the screen's own pixels.

- **Split:** data below, calculated above the diagonal from the upper left to the lower right corner. It cuts
  through voxels, whose two parts then show the two values.
- **Colours:** one scale for data and calculated (viridis), linear or logarithmic, the same for every slice;
  the difference, data minus calculated, has its own, centred on 0 (blue, white, red). A value beyond the ends takes the colour
  of the end. The scale opens at the middle 99 % of the values of both volumes, the logarithmic one no lower than 10⁻⁴ of its top, so that a single bright voxel does
  not darken the rest. The limits can be typed; they enter no number. `colourLimits()` takes
  them from about 200 000 voxels of those in the fit, scattered without a pattern (every n-th voxel would miss whole planes of some
  grids) and the same ones every time, and rounds them to three digits of their range. Each scale (linear, logarithmic, difference)
  keeps the limits typed on it, and a pair with low ≥ high is not taken.
- **Grey** is a voxel left out of the fit, in every view. Its calculated value is still under the pointer.
- **HKL grid:** the lines at whole $h$, $k$, $l$, thinned where they would run together.

A plane file has its one plane and no slider. The page opens at the slice nearest to 0.

## Reading in parts

[`volumeFit.js`](../../web_app/frontend/src/volumeFit.js) starts a worker for each read and ends it
afterwards. The worker holds the HDF5 library (h5wasm 0.11.1 with HDF5 2.3.0, 4.8 MB), which is loaded
on the first read and never with the page. It reads the files in blocks of at most 2²⁰ values.

Measured on an invented pair of 161³ voxels (33 MB and 267 MB), alike in headless Chromium and WebKit, on
the static build and on the local server: 100 MB of the 300 MB were read, in about 0.2 s from a warm disk;
a third of that is the calculated file's `data_values`, read only for the second check above. The result
takes 71 MB (two arrays of doubles and the marks) and the library's own memory 19 MB. All processes of the
browser together rose by about 150 MB in Chromium and 410 MB in WebKit, which had not given it back 1.5 s
after the read (sampled every 40 ms, so a short peak can be higher).

On the page, the same size of pair (161³ voxels, 300 MB) is on screen 0.4 s after a click on the tab, the HDF5
library already in the browser's cache, in headless Chromium and 0.6 s in WebKit from a picked folder, 0.45 s and 0.7 s from the local server, which sends
both files whole. A step of the slider reaches the screen in 8 ms and 17 ms. With the volume shown, all processes of the browser
together take about 650 MB (Chromium) and 1 GB (WebKit), and about 300 to 400 MB more from the local server. When
another run is opened the volume is let go; Chromium gives the memory back at once, WebKit when it likes (level at
1.3 to 1.45 GB over 16 such volumes in a row).

The reader refuses, in words, instead of drawing: a file that is not HDF5, one that is empty, cut short or
damaged, a layout other than `/entry/data`, a result without the fitted record, two grids or cells that
differ, a cell that cannot exist, a failed read, and a pair that fails a check above. It also refuses some
extreme inputs that it could in principle read: a fitted record stored in single precision, values whose
squares a double cannot hold, a cell with an angle near 0.001°, and, from about 10⁻¹⁰ r.l.u. down, steps
that RMCProfile writes back with a rounding that looks like another direction (*measured*: one run with
10⁻¹⁰ was read, one with 10⁻¹¹ refused).
