# QTAIM integration plan: Quantum ESPRESSO

This seed documents an integration target; it does not add an adapter or claim completed validation. The `qtaim` branch starts at the verified Quantum ESPRESSO GitLab `develop` head `91caaf5872c89c80a8ca59926473b226daa0fe39`.

## Native state and density field

`pw.x` is the source of the converged Kohn–Sham state in `outdir/prefix.save`; retain that state, its XML metadata, the full input/output, and every UPF pseudopotential with a checksum. Use `pp.x` to evaluate the selected density directly from that state on its FFT grid. For a periodic full-grid export, use `&PLOT iflag=3, output_format=5`; retain the cell, FFT dimensions, grid origin/order, units, and `pp.x` input alongside the XSF field.

```text
&INPUTPP
  prefix = 'au'
  outdir = './tmp/'
  filplot = 'au.pp'
  plot_num = 21
/
&PLOT
  nfile = 1
  filepp(1) = 'au.pp'
  iflag = 3
  output_format = 5
  fileout = 'au.xsf'
/
```

`plot_num=0` is the pseudo-charge density. For a PAW calculation, `plot_num=17` reconstructs all-electron valence charge and `plot_num=21` adds the PAW core charge; both need a dense real-space grid. Record which field was analyzed. These are native grid samples from the chosen `pw.x` state and pseudopotential, not a basis-independent continuum field. Keep the original plane-wave state and PAW dataset so the field can be regenerated. Quantum ESPRESSO documents charge densities in atomic units and their cell integral as an electron count.

Use `QTAIM-WFX-3.0` only for a direct export that preserves the actual plane-wave coefficients, lattice, reciprocal vectors/cutoff, k-points and weights, occupations, spin/state, and PAW/core metadata. A `pp.x` grid is a native interoperable field record, not by itself a WFX wavefunction. Any grid conversion or orbital fit is a separate approximation; do not label an orbital fit exact. Compare a converter/interpolator with native `pw.x`/`pp.x` evaluations at fixed probe points and report absolute and relative errors, including near nuclei and basin boundaries.

## First acceptance checks

1. Use an isolated H₂ control in a converged cubic cell with a documented H PAW dataset. Check the integrated count, image separation, grid convergence, critical points, and basin properties from the `plot_num=21` field. Keep a `plot_num=0` run separately labeled as pseudo-density.
2. Run neutral fcc Au in the primitive cell (`ibrav=2` or an equivalent explicit cell). Converge `ecutwfc`, `ecutrho`, FFT grid, k mesh, and occupations before comparing fields. Record the lattice constant, XC functional, relativistic/spin-orbit treatment, spin state, smearing and width, symmetry, k-point mesh and shift, and exact Au UPF checksum.
3. Compare the same fcc Au setup with Elk: match the cell, XC, scalar-relativistic or spin-orbit Hamiltonian, electron count, occupations, k-point mesh/shift, and convergence targets. Compare PAW-reconstructed all-electron density with Elk's all-electron density on common probe points, and report grid and basis convergence, pointwise differences, critical-point topology, and basin properties. Do not assume the two codes produce identical fields.
4. Store cell-periodic boundary conditions, density convention, FFT shape, k-point weights, UPF files/checksums, native `prefix.save`, inputs, logs, output field, QTAIM result, and probe-error report together. Re-run the density and topology checks after tightening cutoffs and grids.

No calculations or adapter validation are claimed in this seed.

## Upstream references

- [`pp.x` input and `plot_num` documentation](https://www.quantum-espresso.org/Doc/INPUT_PP.html)
- [QE post-processing guide](https://quantum-espresso.org/Doc/user_guide_PDF/pp_user_guide.pdf)
- [`pp.x` density selection and PAW reconstruction](https://gitlab.com/QEF/q-e/-/blob/develop/PP/src/punch_plot.f90)
- [PAW all-electron density reconstruction](https://gitlab.com/QEF/q-e/-/blob/develop/PP/src/paw_postproc.f90)
