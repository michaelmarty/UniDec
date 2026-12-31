"""Exercise the PDF exporter with real, GUI-independent Matplotlib figures."""

from pathlib import Path
import re
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.figure import Figure
import numpy as np

from unidec.modules.isolated_packages.pdf_writer import write_pdf_report
from unidec.modules.peakstructure import Peak


class TestPdfWriter(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.report = Path(directory.name) / "run_report.pdf"
        self.config = SimpleNamespace(filename="sample_1.txt", error=0.95, peakplotthresh=0.5,
                                      report_dict=lambda: {"startz": 8, "endz": 12})

    def test_report_exports_plots_markers_and_paginated_tables_without_latex(self):
        mass_figure = Figure(figsize=(6, 3))
        mass_axes = mass_figure.subplots()
        mass_axes.plot([100, 101], [10, 3])
        mass_title = mass_axes.set_title("Mass distribution", usetex=True)
        spectrum = Figure()
        spectrum_axes = spectrum.subplots()
        spectrum_title = spectrum_axes.set_title("m/z spectrum", usetex=True)
        trace, = spectrum_axes.plot([50, 51], [0.9, 0.2])
        heatmap = Figure()
        heatmap.subplots().imshow([[1, 2], [3, 4]])

        peaks = [Peak() for _ in range(35)]
        for index, peak in enumerate(peaks):
            peak.mass, peak.height, peak.label = 100 + index, 10, f"Peak {index + 1}"
        first = peaks[0]
        first.marker, first.textmarker, first.color = "v", "\u25bd", "tab:blue"
        first.mztab, first.mztab2 = [[50, 4], [51, 1]], [[50, 0.9], [51, 0.2]]
        ignored = peaks[-1]
        ignored.ignore = True
        ignored.mztab, ignored.mztab2 = [[51, 4]], [[51, 0.9]]
        parameter_values = {"startz": 8, "endz": 12}
        parameter_values.update({f"parameter_{index}": index for index in range(30)})
        self.config.report_dict = lambda: parameter_values
        pages = []
        original_save = PdfPages.savefig

        def check_page(pdf, figure, **kwargs):
            pages.append(figure)
            if figure is spectrum:
                _, markers = spectrum_axes.lines
                self.assertEqual(markers.get_marker(), first.marker)
                self.assertEqual(markers.get_color(), first.color)
                np.testing.assert_array_equal(markers.get_xdata(), [50])
                np.testing.assert_array_equal(markers.get_ydata(), [0.9])
            return original_save(pdf, figure, **kwargs)

        self.report.write_bytes(b"previous report")
        with patch.object(PdfPages, "savefig", check_page), patch(
            "subprocess.Popen", side_effect=AssertionError("PDF export launched an external process")
        ):
            write_pdf_report(self.report, self.config, iter(peaks), [spectrum, heatmap],
                             mass_figure=mass_figure, spectrum_axes=spectrum_axes)

        data = self.report.read_bytes()
        self.assertTrue(data.startswith(b"%PDF-"))
        self.assertTrue(data.rstrip().endswith(b"%%EOF"))
        first_page, continuation, raw_page, heatmap_page, parameters_page, parameters_continuation = pages
        self.assertIs(raw_page, spectrum)
        self.assertIs(heatmap_page, heatmap)
        self.assertEqual(len(first_page.axes[0].images), 1)
        peak_tables = [page.axes[-1].tables[0] for page in (first_page, continuation)]
        for table in peak_tables:
            self.assertEqual(table[0, 0].get_text().get_text(), "Symbol")
            self.assertEqual(table[0, 3].get_text().get_text(), "Name")
        self.assertEqual(peak_tables[0][1, 0].get_text().get_text(), first.textmarker)
        self.assertNotEqual(peak_tables[0][1, 0].get_facecolor(), peak_tables[0][2, 0].get_facecolor())
        labels = [table[row, 3].get_text().get_text() for table in peak_tables
                  for row in range(1, len(table.get_celld()) // 4)]
        self.assertEqual(labels, [peak.label for peak in peaks])
        parameters = parameters_page.axes[0].tables[0]
        self.assertEqual(parameters[1, 0].get_text().get_text(), "startz")
        self.assertEqual(parameters[1, 1].get_text().get_text(), "8")
        last_parameters = parameters_continuation.axes[0].tables[0]
        self.assertEqual(last_parameters[0, 0].get_text().get_text(), "Parameter")
        self.assertEqual(last_parameters[2, 0].get_text().get_text(), "parameter_29")
        self.assertEqual(list(spectrum_axes.lines), [trace])
        self.assertTrue(mass_title.get_usetex())
        self.assertTrue(spectrum_title.get_usetex())

    def test_report_renders_without_peaks_or_figures(self):
        write_pdf_report(self.report, self.config, [], [])
        data = self.report.read_bytes()
        self.assertTrue(data.startswith(b"%PDF-"))
        self.assertEqual(len(re.findall(rb"/Type\s*/Page\b", data)), 2)

    def test_failed_render_preserves_existing_report_and_removes_temporary_pdf(self):
        self.report.write_bytes(b"previous report")
        broken = Figure()
        with patch.object(broken, "savefig", side_effect=OSError("render failed")):
            with self.assertRaisesRegex(OSError, "render failed"):
                write_pdf_report(self.report, self.config, [], [broken])
        self.assertEqual(self.report.read_bytes(), b"previous report")
        self.assertEqual(list(self.report.parent.iterdir()), [self.report])

    def test_report_propagates_failure_to_create_temporary_file(self):
        missing_directory = self.report.parent / "missing"
        with self.assertRaises(FileNotFoundError):
            write_pdf_report(missing_directory / self.report.name, self.config, [], [])
        self.assertEqual(list(self.report.parent.iterdir()), [])
