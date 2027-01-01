# Export a conventional MS PDF report

In the **UniDec** GUI, deconvolve your spectrum and pick peaks to populate the
plots and peak assignments. Choose **File > Save Figure Presets > Generate PDF
Report**. The export uses Matplotlib, which is included with UniDec.

The PDF includes the input filename, export time, and fit statistic. When the
deconvolved mass plot is available, it appears above the colored peak table so
you can compare the symbols directly. The m/z spectrum uses matching symbols for
charge-state assignments that pass the same intensity threshold used by Plot 4
(**Individual Peaks**). The remaining available plots, including the **Mass vs.
Charge** heatmap, appear on their own pages. The report ends with the current
analysis parameters. Long tables continue onto additional pages with repeated
column headings.

Find `report.pdf` in the analysis output folder, typically
`<input-stem>_unidecfiles`. In a legacy output folder the report keeps the input
prefix, for example `sample_report.pdf`. Exporting again replaces the existing
report after the new PDF has been written successfully.
