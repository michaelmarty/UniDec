# Ubiquitin drift-tube IM-MS fixture

`field_3.npz` is adapted from the room-temperature denatured ubiquitin
measurements by Xudong Wang and colleagues. The source data and worksheets
are distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
[Source dataset, version 1](https://doi.org/10.6084/m9.figshare.25145867.v1) ·
[Wang et al., 2025](https://doi.org/10.1038/s41467-025-59065-x)

The source member is
`VT-data-figshare/2. Ubiquitin-VT/295K/XW_20230601_UBI_IMS3.raw` in
`VT-data-figshare.7z` (MD5 `ad24327abdb194566106d58d5615a0fd`).
The SHA-256 values for the scan data and index are
`0adc35d27bea4a0c9c336303568ebb8bad2a22e036f3db2cf3b02a83f466f55d`
(`_FUNC001.DAT`) and
`e6dc3592635ca1bff5ee36cdc1367ddd10c231c17a79b070e879b1ae2962855c`
(`_FUNC001.IDX`).

Decode the calibrated m/z and intensities from function 1 with
[OpenWRaw 5.0.0](https://pypi.org/project/openwraw/5.0.0/) using
`RawReader.read_spectrum(1, scan_index)`. The 1,600 zero-based scans form
eight consecutive 200-bin arrival-time blocks. The authors' worksheets
use 80 microseconds per bin. Map each scan to bin `scan_index % 200` and
keep bins 67–123 inclusive (5.36–9.84 ms). Round every calibrated m/z to the
nearest integer Th and sum intensities across scans into the common
830–1250 Th grid. The 421-by-57 array contains the summed counts from the
whole retained rectangle, including signal outside the four target peaks.

## Reference values and calibration

The mass reference is **8,564.8 Da** for unmodified ubiquitin. The published
mass spectrum (Figure 2c) identifies the charge states. The regression searches
charges +5 through +13 together and checks that the reconstructed +7, +8, +9
and +10 assignments each account for a majority of the signal around their
observed m/z peaks. The shared mass and CCS ranges admit adjacent assignments
to each peak. The 15 Da mass tolerance allows for the acquisition's mass
offset and gridding at 1 Th on input and 5 Da on output.
[Independent ubiquitin mass reference](https://www.agilent.com/cs/library/technicaloverviews/public/si-00933_Ubiquitins_500ms_appn.pdf)

The dataset directory `5. Spreadsheets/Denatured Ubiquitin` contains
`DeUBI-7+ -295K.xlsx`, `DeUBI-8+ -295K.xlsx`, and
`DeUBI-10+ -295K.xlsx` in the respective charge subdirectories. Row 13
of `EXPERIMENTAL PARAMETERS` gives field 3 as 287.5 V, 2.0448 Torr and
299.575 K. In `PEAK FITTING`, cell W3 records the 45 cm drift tube and
cell W5 records the 4.002602 Da helium mass. Cells C11 and C15 report the
extra-tube arrival delay and the helium CCS from the authors' fit across
five fields. The worksheet arrival-time profiles for these three charges
match the corresponding field in the raw series.

| Charge | Extra-tube delay (ms) | Stepped-field CCS (Å²) |
| --- | --- | --- |
| +7 | 2.45297731 | 1328.62 |
| +8 | 1.78411126 | 1562.19 |
| +10 | 0.84428926 | 1891.28 |

The native run uses one common instrument configuration and a zero delay.
After reconstruction, the test removes each worksheet delay from the
charge-resolved CCS profile using the linear Mason–Schamp conversion. It
compares the resulting half-height centroid near the recovered mass with
the stepped-field reference. The 2.5% tolerance allows for the 80 µs
arrival-time sampling, the 5 Å² CCS grid, and the difference between a
centroid and the worksheet's fitted peak position. The available +9
worksheet profile could not be matched to the corresponding raw field, so
the +9 assertion checks charge recovery.
