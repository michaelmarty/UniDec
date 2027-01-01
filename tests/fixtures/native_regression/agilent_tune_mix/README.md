# Agilent positive tune-mix drift-tube traces

`traces.csv` is derived from the measured arrival-time data in
[Bilbao et al., Figure 2A](https://doi.org/10.1002/pmic.202200436).
The source is [`DT.mza` at revision `51369f54`](https://github.com/EMSL-Computing/CCSz-demo/blob/51369f54f2050377138b8558c6b1ac9d460569eb/RawDataMza/DT.mza).
Its SHA-256 is `90750419c7ed746f3f5ca5a188f8f2d34a35e833c5d937335fba9b906b93e95b`.
The source repository distributes the data with its [BSD 2-Clause license](LICENSE).

The MZA metadata identifies a demultiplexed, frame-summed acquisition with an
intensity threshold of 20. Use positive MS1 frame 1, skipping any summed frame
spectrum (mobility bin 0). At each arrival-time bin, select m/z points within
0.095 Th of the tabulated monoisotopic m/z, sum their intensities and compute an
intensity-weighted m/z. For each ion retain bins within 0.5 ms of its strongest
bin, using the original arrival times. The CSV contains the 25 retained bins
for each of the three held-out ions.

## Calibration and references

Apply Stow et al.'s single-field nitrogen calibration with
`t_A = t_fix + beta * CCS * sqrt(reduced_mass) / z`. Use 28.00615 Da for the
nitrogen mass and subtract 1.007276466621 Da from the tabulated m/z to obtain
the neutral mass used by UniDec for these protonated ions. With the same
extraction procedure, the m/z 322.0481 and 1521.9715 calibrants have
intensity-weighted arrival times of 20.7057569626 and 43.7942889744 ms. Use
their stepped-field CCS values of 153.73 and 316.96 square angstroms to fit
`beta = 0.02618002118` and `t_fix = 0.27927767618 ms`.
UniDec's Agilent mode folds the square root of the nitrogen mass into the
slope passed as `driftlength`.

[Lee et al., Table 1](https://academic.oup.com/view-large/405569441) identifies
the tune-mix ions as singly protonated and provides their reference m/z.
[Stow et al., Table 2](https://doi.org/10.1021/acs.analchem.7b01729) provides
the independent stepped-field nitrogen CCS references.

| Reference m/z | Charge | Stepped-field CCS (square angstroms) |
| --- | --- | --- |
| 622.0290 | +1 | 202.96 |
| 922.0098 | +1 | 243.64 |
| 1221.9906 | +1 | 282.20 |

The native test projects the measured traces onto mass, charge and CCS grids.
The charge range includes +1 and +2, with a common CCS window of 150–350 square
angstroms that admits the singly charged assignments. This exercises
charge-resolved output under a CCS constraint. All three references are small
molecules with a single charge.

The 25 ppm mass allowance accounts for the source centroids' offsets of about
16–25 ppm from the tabulated m/z. The test also allows half of a 0.02 Th input
bin. Forward interpolation onto the 1 Da mass grid preserves the centroid.
The CCS tolerance is 1% to accommodate the published 0.54% mean absolute
single-field bias against stepped-field measurements and the 0.5-square-angstrom
CCS grid.
