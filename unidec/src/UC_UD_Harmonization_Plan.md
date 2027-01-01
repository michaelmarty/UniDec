# UniChrom and UniDec Harmonization Plan

**Status: Complete.**

This plan covers deconvolution and post-fit output in coupled UniChrom
(`chromsig > 0`). With `chromsig = 0`, MetaUniDec uses the standard UniDec
deconvolution core independently on each window. Preprocessing and peak
picking are outside the scope. [Native dispatch](UniDec.c#L75)

## Completed

- **`orbimode`**. Both coupled solvers apply UniDec's `1/z` charge
  scaling after fitting, before reconvolution and conversion to mass.
  Focused native tests verify raw and reconvolved outputs in both solvers
  and compare the FFT result to a multi-charge reference.

- **`rescale_newblur`**. Apply one factor to the reconvolved charge cube.
  Both solvers divide the run's maximum observed m/z intensity by the
  maximum fitted m/z intensity, calculated before `orbimode`. The same
  factor applies to every window, preserving relative intensities in the
  m/z and mass outputs. Existing `datanorm=1` normalization takes precedence.
  A missing flag in a coupled project defaults to off. The isolated Windows
  native build passed 49 regression tests, including relative window
  intensities, raw output, normalization precedence, and blank windows.
  [Standalone fit scaling](udcore.c#L1065)

- **`doubledec`**. Both solvers apply DoubleDec to each window on the shared
  mass axis and restore its pre-DoubleDec trapezoidal integral. The native
  runner then rebuilds the aggregate from the resulting mass grid using
  the existing aggregate normalization. Blank windows remain blank.
  Enabling the option requires the existing embedded
  `/config/doubledec_kernel` dataset. The isolated Windows build passed
  113 tests, including both coupled solvers, kernel resampling, invalid
  kernels, and standalone DoubleDec parity.

- **UniChrom controls**. Charge Scaling uses the existing control.
  Rescale Reconvolved Output and Double Deconvolution have UniChrom
  controls. The kernel picker validates a two-column mass spectrum and
  embeds it in the project.

## Closed decisions

Coupled UniChrom uses the magnitude of `mzsig` for the peak width and
applies the same adjoint for either sign. Baseline handling stays with
the existing preprocessing controls.

## Final validation

The isolated Windows IntelLLVM build passed 134 native, scoring, and
configuration regressions. The Windows headless suite passed 389 of 390
tests with one skip. Three Windows GUI tests passed, including the kernel
picker and the settings round trip after removal of the original kernel
file. The native suite covers both coupled solvers, relative window
intensities, blank windows, and the aggregate rebuilt from per-window
DoubleDec results. [Native workflow tests](../../tests/test_unichrom_native.py) ·
[GUI workflow tests](../../tests/test_gui_launch.py)
