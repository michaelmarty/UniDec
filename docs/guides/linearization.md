# Spectrum linearization

The **Bin Every** setting controls spacing for linearization. Existing numeric
`linflag` values keep their meaning in text configs, presets, HDF5, and the
batch CSV **Config Data Lintype** column.

| Value | Mode | Axis |
| --- | --- | --- |
| 0 | Integrate | Constant m/z spacing |
| 1 | Integrate | Constant resolution |
| 2 | Nonlinear (default) | Merge adjacent input points |
| 3 | Interpolate | Constant m/z spacing |
| 4 | Interpolate | Constant resolution |
| 5 | Linear Smart | Constant m/z spacing |
| 6 | Linear Resolution Smart | Constant resolution |

Smart distributes each raw point over its cell, bounded halfway to its
neighbors, and sums cell overlaps with output bins. Gaps exceeding three times
the smaller neighboring spacing are clipped rather than filled. Smart uses the
same bracketing axes as Integrate and conserves total input intensity.
Interpolate does not conserve the total. Subsequent background subtraction,
thresholding, or normalization can change the total in any mode.

Smart falls back to Integrate on the same axis when the adjacent-lag
autocorrelation ratio is below 0.5. This is a heuristic for centroided data,
not an instrument metadata check: sparsely sampled profile spectra can also
fall below the cutoff. Empty, singleton, and all-zero spectra are supported.
The conventional MS dropdown appends the two Smart choices; unknown saved
values load as Nonlinear.

MetaUniDec and UniChrom collection projects retain their existing Nonlinear
binning behavior.
