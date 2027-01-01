"""Render and inspect the GUI-independent one-dimensional plots with Agg."""

from io import BytesIO
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import matplotlib as mpl
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import to_rgba
import numpy as np

from unidec.modules.plotting.plot1d import Plot1dBase


class TestPlot1d(unittest.TestCase):
    def setUp(self):
        self.plot = Plot1dBase()
        self.canvas = FigureCanvasAgg(self.plot.figure)
        self.addCleanup(self.plot.figure.clear)
        self.x = np.array([1., 2., 3.])
        self.y = np.array([2., 6., 3.])

    def config(self, *, publicationmode=0, datanorm=0, htmode=False):
        return SimpleNamespace(publicationmode=publicationmode, datanorm=datanorm, htmode=htmode)

    def test_line_plot_scales_mass_and_refresh_resets_overlays(self):
        plot = self.plot
        plot.mlist, plot.colors, plot.x1, plot.x2 = [1], ["red"], 1, 2
        plot.zoomvals = [0, 1, 0, 1]
        masses = self.x * 20000
        with patch.object(plot, "repaint", wraps=plot.repaint) as repaint:
            plot.plotrefreshtop(masses, self.y, title="Mass spectrum", ylabel="Intensity",
                                color="blue", label="sample", test_kda=True, nticks=4, zoomout=True)
            repaint.assert_called_once_with(setupzoom=True, resetzoom=True)
        np.testing.assert_array_equal(plot.data, np.column_stack((masses, self.y)))
        np.testing.assert_array_equal(plot.subplot1.lines[0].get_xdata(), [20, 40, 60])
        self.assertEqual(plot.subplot1.get_xlim(), (20, 60))
        self.assertEqual(plot.subplot1.get_xlabel(), "Mass (kDa)")
        self.assertEqual(plot.subplot1.get_title(), "Mass spectrum")
        self.assertEqual(plot.subplot1.lines[0].get_label(), "sample")
        self.assertEqual(plot.subplot1.lines[0].get_color(), "blue")
        self.assertTrue(plot.flag)
        self.assertIsNone(plot.zoomvals)
        self.assertEqual((plot.mlist, plot.colors, plot.x1, plot.x2), ([], [], None, None))
        plot.plotadd(masses, self.y + 1, "red", "overlay", nopaint=False, linestyle="--")
        np.testing.assert_array_equal(plot.subplot1.lines[1].get_xdata(), [20, 40, 60])
        self.assertEqual(plot.subplot1.lines[1].get_label(), "overlay")
        plot.plotadd(masses, self.y)
        output = BytesIO()
        self.canvas.print_png(output)
        self.assertTrue(output.getvalue().startswith(b"\x89PNG\r\n\x1a\n"))

    def test_publication_layout_and_empty_line_input(self):
        plot = self.plot
        plot.plotrefreshtop(self.x, self.y, config=self.config(), xlabel="m/z",
                            test_kda=False, integerticks=True)
        self.assertEqual(plot._axes, [0.2, 0.11, 0.75, 0.8])
        self.assertIn(r"$\it{m/z}$", plot.subplot1.get_xlabel())
        np.testing.assert_array_equal(plot.subplot1.get_xticks(), [1, 2, 3])
        plot.plotrefreshtop(self.x, self.y, config=self.config(publicationmode=1, datanorm=1), nopaint=True)
        self.assertEqual([tick.get_text() for tick in plot.subplot1.get_yticklabels()], ["0", "%", "100"])
        self.assertFalse(plot.subplot1.spines["top"].get_visible())
        explicit = Plot1dBase(axes=[0.15, 0.15, 0.7, 0.7])
        explicit.plotrefreshtop(self.x, self.y, config=self.config(publicationmode=1), nopaint=True)
        self.assertEqual(explicit._axes, [0.15, 0.15, 0.7, 0.7])
        self.assertEqual(explicit.subplot1.get_ylabel(), "Intensity")
        ht = Plot1dBase()
        before = ht._axes.copy()
        ht.plotrefreshtop(self.x, self.y, config=self.config(htmode=True), nopaint=True)
        self.assertEqual(ht._axes, before)
        plot.plotrefreshtop([], [], config=self.config(publicationmode=1, datanorm=1), test_kda=True)
        self.assertEqual(plot.data.shape, (0, 2))
        self.assertFalse(plot.kda)
        self.assertTrue(np.isfinite(plot.subplot1.get_xlim()).all())
        plot.plotrefreshtop(np.float64(50000), np.float64(3), test_kda=True, marker="o")
        np.testing.assert_array_equal(plot.subplot1.lines[0].get_xdata(), [50])
        np.testing.assert_array_equal(plot.subplot1.lines[0].get_ydata(), [3])

    def test_insets_use_kda_limits_and_leave_global_style_unchanged(self):
        masses = self.x * 3000
        original = {key: mpl.rcParams[key] for key in ("figure.dpi", "lines.linewidth")}
        self.plot.insetplot(self.x, self.y, masses, self.y)
        self.assertEqual(self.plot.axins.get_xlim(), (3, 9))
        self.assertEqual(self.plot.axins.get_xlabel(), "Mass (kDa)")
        self.assertEqual({key: mpl.rcParams[key] for key in original}, original)
        another = Plot1dBase()
        FigureCanvasAgg(another.figure)
        another.multiplot(self.x, self.y, masses, self.y)
        self.assertEqual(len(another.figure.axes), 8)
        for inset in another.insetaxes:
            np.testing.assert_array_equal(inset.lines[0].get_xdata(), [3, 6, 9])
            self.assertEqual(inset.get_xlim(), (3, 9))
        another.figure.canvas.draw()

    def test_errorbars_and_fill_share_scaled_x_coordinates(self):
        plot = self.plot
        masses = self.x * 20000
        plot.plotrefreshtop(masses, self.y, test_kda=True, nopaint=True)
        plot.errorbars(masses, self.y, yerr=[1, 2, 1], newlabel="uncertainty")
        plot.errorbars(masses, self.y, yerr=1, nopaint=False)
        bars = plot.subplot1.containers[0].lines[2][0]
        np.testing.assert_array_equal(bars.get_segments()[1], [[40, 4], [40, 8]])
        plot.filledplot(masses, self.y, color="cyan")
        region = plot.subplot1.collections[-1].get_paths()[0].vertices
        self.assertEqual((region[:, 0].min(), region[:, 0].max()), (20, 60))
        np.testing.assert_array_equal(plot.data[:, 0], masses)

    def test_histograms_use_bin_midpoints_and_add_legend_only_for_labels(self):
        plot = self.plot
        samples = [[-8, -6, -4], [], [1, 2, 3, 3]]
        plot.histogram(samples, labels=[1, 2, 3], title="Distribution")
        frequencies, edges = np.histogram(samples[-1], density=True)
        np.testing.assert_allclose(plot.data, np.column_stack(((edges[:-1] + edges[1:]) / 2, frequencies)))
        self.assertEqual([label.get_text() for label in plot.subplot1.legend_.get_texts()], ["KD1", "KD3"])
        plot.histogram([self.x])
        self.assertIsNone(plot.subplot1.get_legend())
        plot.histogram([[]])
        self.assertIsNone(plot.data)

    def test_bars_render_labels_and_scalar_or_asymmetric_errors(self):
        plot = self.plot
        colors = ["red", "blue", "green"]
        labels = ["A", "B", "C"]
        plot.barplottop(self.x, self.y, labels, colors)
        self.assertEqual([label.get_text() for label in plot.subplot1.get_xticklabels()], labels)
        self.assertEqual([bar.get_height() for bar in plot.subplot1.patches], self.y.tolist())
        self.assertEqual(plot.subplot1.patches[0].get_facecolor(), to_rgba("red"))
        plot.barplottop([], [], [], [], repaint=False)
        self.assertEqual(len(plot.subplot1.patches), 0)
        for values, errors, limits in [
            (self.y, 1, (0, 7)),
            (-self.y, [1, 1, 4], (-7, 1)),
            ([-1, 2, 4], [[2, 1, 1], [1, 4, 1]], (-3, 6)),
            (self.y, None, (0, 6)),
        ]:
            with self.subTest(values=values, errors=errors):
                plot.barplottoperrors(self.x, values, labels, colors, yerr=errors)
                self.assertEqual(plot.subplot1.get_ylim(), limits)
        plot.barplottoperrors(self.x, np.zeros(3), labels, colors, repaint=False)
        self.assertLess(*plot.subplot1.get_ylim())
        plot.barplottoperrors([], [], [], [], repaint=False)
        self.assertFalse(plot.subplot1.patches)

    def test_color_mapped_segments_and_scale_reset(self):
        plot = self.plot
        masses = self.x * 20000
        defects = np.array([0.1, 0.6, 0.2])
        plot.colorplotMD(masses, self.y, defects, max=1, test_kda=True, nticks=5, integerticks=True)
        color_line = plot.subplot1.collections[0]
        np.testing.assert_array_equal(color_line.get_segments()[0], [[20, 2], [40, 6]])
        np.testing.assert_array_equal(color_line.get_array(), defects)
        self.assertEqual(color_line.get_clim(), (0, 1))
        self.assertEqual(plot.cbar.ax.get_ylabel(), "Mass Defect")
        plot.colorplotMD(self.x, self.y, defects, max=20, config=self.config(publicationmode=1), nopaint=True)
        np.testing.assert_array_equal(plot.subplot1.collections[0].get_segments()[0], [[1, 2], [2, 6]])
        self.assertEqual(plot.kdnorm, 1)
        self.assertEqual(plot.subplot1.get_ylabel(), "Relative Intensity")
        self.assertEqual(plot.cbar.ax.get_yticklabels()[-1].get_text(), "20")
        plot.colorplotMD([], [], [], test_kda=True)
        self.assertFalse(plot.subplot1.collections[0].get_segments())

    def test_scatter_and_centroids_render_the_input_coordinates(self):
        plot = self.plot
        points = np.column_stack((self.x, self.y))
        plot.scatterplottop(self.x, self.y, color="blue")
        np.testing.assert_array_equal(plot.subplot1.collections[0].get_offsets(), points)
        plot.scatterplottop([], [], repaint=False)
        self.assertEqual(len(plot.subplot1.collections[0].get_offsets()), 0)
        plot.centroid_plot(points)
        np.testing.assert_array_equal(plot.subplot1.lines[0].get_xdata()[:3], [1, 1, None])
        np.testing.assert_array_equal(plot.subplot1.lines[0].get_ydata()[:3], [0, 2, None])
        plot.add_centroid(points, color="red", repaint=False)
        plot.add_centroid(points, color="blue", repaint=True)
        plot.add_centroid(np.empty((0, 2)))
        self.assertEqual(len(plot.subplot1.lines), 3)
        plot.centroid_plot(np.empty((0, 2)), repaint=False)
        self.assertEqual(len(plot.subplot1.lines[0].get_xdata()), 0)
        plot.centroid_plot(np.empty((0, 2)), repaint=True)
