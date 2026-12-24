### Volume Fit, the first step: reading the 3D volumes

- Groundwork for a page that shows the measured 3D scattering volume beside the one RMCProfile fitted;
  nothing is on screen yet. The app can read a run's `x.h5` and `x_calc.h5` in the browser, in parts, and
  cut the planes HK, HL and KL without interpolation. The calculated volume is the fitted one, with scale
  and offset, and the pair is checked against the misfit RMCProfile stored.
- It uses the HDF5 library h5wasm (NIST), which is loaded only when a volume is read. Its licence is in
  `licenses/h5wasm.txt`.
