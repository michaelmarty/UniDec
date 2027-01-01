from io import BytesIO
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import matplotlib as mpl
from matplotlib import rc_context
from matplotlib.backends.backend_agg import FigureCanvasAgg
import numpy as np

from unidec.modules.plotting.PlotBase import PlotBase


class TestPlotBase(unittest.TestCase):
    def setUp(self):
        self.plot = PlotBase()
        self.axes = self.plot.get_blank_axis()

    def test_geometry_colors_and_aspect(self):
        explicit_axes = [0.1, 0.2, 0.5, 0.6]
        explicit = PlotBase(axes=explicit_axes)
        small = PlotBase(figsize=(4, 4))
        np.testing.assert_allclose(small.get_blank_axis().get_position().bounds, [0.2, 0.2, 0.7, 0.7])
        np.testing.assert_allclose(explicit.get_blank_axis().get_position().bounds, explicit_axes)
        np.testing.assert_allclose(self.plot.get_blank_axis(explicit_axes).get_position().bounds, explicit_axes)
        self.plot.set_color([51, 102, 153])
        np.testing.assert_allclose(self.plot.figure.get_facecolor(), [0.2, 0.4, 0.6, 1])
        self.plot.aspect = "equal"
        self.plot.set_aspect()
        self.assertEqual(self.plot.subplot1.get_aspect(), 1)
        self.plot.set_aspect("auto")
        self.assertEqual(self.plot.subplot1.get_aspect(), "auto")

    def test_repaint_and_zoom_state(self):
        bare = PlotBase()
        bare.repaint(resetzoom=True)
        bare.get_zoomvals()
        self.assertIsNone(bare.zoomvals)
        bare.zoom = SimpleNamespace(xzoom=None, yzoom=None)
        bare.get_zoomvals()
        self.assertIsNone(bare.zoomvals)
        self.axes.plot([1, 5], [2, 10], linewidth=2.5)
        self.plot.repaint(setupzoom=True)
        self.assertEqual(self.plot.get_linewidth(), 2.5)
        self.plot.get_zoomvals()
        self.assertEqual(self.plot.zoomvals, [1, 5, 2, 10])
        self.plot.set_zoomvals([2, 4, 3, 9])
        x, y = self.plot.get_limits()
        np.testing.assert_array_equal(x, [2, 4])
        np.testing.assert_array_equal(y, [3, 9])
        self.plot.zoom = Mock(xzoom=None, yzoom=None)
        self.plot.get_zoomvals()
        self.assertEqual(self.plot.zoomvals, [1, 5, 2, 10])
        self.plot.zoom.xzoom = [2, 4]
        self.plot.zoom.yzoom = [3, 9]
        self.plot.get_zoomvals()
        self.plot.set_zoomvals()
        self.plot.zoom.set_xlim.assert_called_once_with(2, 4)
        self.plot.zoom.set_ylim.assert_called_once_with(3, 9)
        self.plot.reset_zoom()
        self.assertIsNone(self.plot.zoomvals)

    def test_export_formats_and_save_options(self):
        self.axes.plot([1, 2], [3, 4])
        self.assertIn(b"<svg", self.plot.get_svg())
        self.plot.canvas = FigureCanvasAgg(self.plot.figure)
        self.assertIn(b"<svg", self.plot.get_svg())
        self.assertTrue(self.plot.get_png().startswith(b"\x89PNG"))
        with patch.object(self.plot.figure, "savefig") as save:
            self.plot.on_save_fig(None, None)
            save.assert_not_called()
            target = BytesIO()
            self.plot.on_save_fig(None, target)
            save.assert_called_once_with(target, transparent=True, dpi=None)
            save.reset_mock()
            self.plot.on_save_fig(None, target, transparent=False, dpi=200)
            save.assert_called_once_with(target, transparent=False, dpi=200)

    def test_exports_numeric_data_when_set(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "plot.txt"
            self.plot.write_data(path)
            self.assertFalse(path.exists())
            self.plot.data = np.array([[1, 2], [3, 4]])
            self.plot.write_data(path)
            np.testing.assert_array_equal(np.loadtxt(path), self.plot.data)

    def test_mass_units_and_axis_formatting(self):
        for values in ([10, 30000, 40000], [0, 1, 160000]):
            self.plot.kda_test(values)
            self.assertEqual((self.plot.xlabel, self.plot.kda, self.plot.kdnorm), ("Mass (kDa)", True, 1000))
        for values in ([1, 2], [], None):
            self.plot.kda_test(values)
            self.assertEqual((self.plot.xlabel, self.plot.kda, self.plot.kdnorm), ("Mass (Da)", False, 1))
        label = self.plot.format_axis_label("Observed m/z")
        self.assertEqual(label, r"Observed $\it{m/z}$")
        self.assertEqual(self.plot.format_axis_label(label), label)
        self.assertEqual(self.plot.format_axis_label("Mass"), "Mass")
        self.assertIsNone(self.plot.format_axis_label(None))

    def test_annotations_remove_every_line_and_allow_detached_artists(self):
        self.plot.kdnorm = 1000
        self.plot.plotadddot(2000, 5, "red", "o")
        np.testing.assert_array_equal(self.axes.lines[0].get_xdata(), [2])
        with patch.object(self.plot, "repaint") as repaint:
            self.plot.add_rect(1, 2, 3, 4, nopaint=True)
            repaint.assert_not_called()
            self.plot.add_rect(2, 3, 4, 5)
            repaint.assert_called_once_with()
            self.plot.addtext("range", 2000, 10, hlines=True, range=(1000, 3000), nopaint=True)
            self.plot.addtext("center", 2000, 5, ymax=10, xmax=4000)
            self.plot.addtext("label only", 3000, 2, vlines=False)
        self.assertEqual(len(self.axes.collections), 5)
        self.assertEqual(self.plot.text[0].get_position(), (2, 10))
        self.plot.text[0].remove()
        self.plot.lines[0].remove()
        self.plot.textremove()
        self.assertEqual(self.axes.texts[:], [])
        self.assertEqual(self.axes.collections[:], [])
        self.plot.textremove()
        self.plot.clear_plot()
        self.assertEqual(self.plot.figure.axes, [])
        self.assertFalse(self.plot.kda)
        self.assertEqual(self.plot.kdnorm, 1)

    def test_legend_ticks_title_and_colormap(self):
        self.axes.plot([1, 2], [3, 4], label="Trace")
        self.plot.set_nticks(4)
        locator = self.axes.xaxis.get_major_locator()
        self.plot.normalticks = False
        self.plot.set_nticks(2)
        self.assertIs(self.axes.xaxis.get_major_locator(), locator)
        self.plot.add_legend()
        self.assertEqual(self.axes.get_legend().get_texts()[0].get_text(), "Trace")
        self.plot.add_legend(location=2, anchor=(0, 1))
        self.plot.add_title("Spectrum")
        self.assertEqual(self.axes.get_title(), "Spectrum")
        self.plot.cmap = "b'Greys'"
        self.plot.set_tickcolor()
        self.assertEqual((self.plot.cmap, self.plot.tickcolor), ("Greys", "black"))
        self.plot.cmap = b"viridis"
        self.plot.set_tickcolor()
        self.assertEqual((self.plot.cmap, self.plot.tickcolor), ("viridis", "white"))

    def test_charge_curve_and_style_loading(self):
        for repaint in (False, True):
            curve, values = self.plot.draw_mz_curve([101, 3, 1, 1], repaint=repaint)
            self.assertEqual(values, [101, 3, 1, 1])
            xs = curve.get_paths()[0].vertices[:, 0]
            self.assertTrue(np.any(np.isclose(xs, 151)))
            self.assertTrue(np.any(np.isclose(xs, 76)))
        self.plot.config = SimpleNamespace(mplstylefile="default")
        with mpl.rc_context():
            self.plot.update_style()
            with patch("builtins.print") as output:
                self.plot.update_style("unknown-unidec-style")
            self.assertIn("Failed to load style file:", output.call_args.args)

    def test_programmatic_save_filters_options_and_skips_missing_path(self):
        plot = self.plot
        with patch.object(plot.figure, "savefig") as savefig:
            self.assertIsNone(plot.on_save_fig(None, None))
            savefig.assert_not_called()
            plot.on_save_fig(None, "default.svg")
            savefig.assert_called_once_with("default.svg", transparent=True, dpi=None)
            plot.on_save_fig(None, "custom.png", transparent=False, dpi=120, bbox_inches="tight")
            savefig.assert_called_with("custom.png", transparent=False, dpi=120)

        output = BytesIO()
        with rc_context({"savefig.format": "png"}):
            plot.on_save_fig(None, output)
        self.assertTrue(output.getvalue().startswith(b"\x89PNG\r\n\x1a\n"))
