import unittest
from types import SimpleNamespace
from unittest.mock import patch

from matplotlib.axes import Axes
from matplotlib.image import AxesImage, NonUniformImage
from matplotlib.ticker import FixedLocator, MaxNLocator
import numpy as np

from unidec.modules.plotting.plot2d import Plot2dBase


class TestPlot2d(unittest.TestCase):
    def setUp(self):
        self.plot = Plot2dBase()
        self.x = np.array([100., 200., 300.])
        self.y = np.array([1., 2., 3.])
        self.values = np.arange(1., 10.).reshape(3, 3)
        self.config = SimpleNamespace(discreteplot=1, publicationmode=0, intscale="Linear", cmap="viridis")

    def test_explicit_grid_uses_default_configuration_and_exports_aligned_rows(self):
        self.plot.contourplot(xvals=self.x, yvals=self.y, zgrid=self.values, title="Test map")
        np.testing.assert_array_equal(self.plot.data, [
            [x, y, self.values[i, j]] for i, x in enumerate(self.x) for j, y in enumerate(self.y)])
        self.assertTrue(self.plot.flag)
        self.assertEqual(self.plot.subplot1.get_title(), "Test map")
        self.assertEqual(self.plot.subplot1.get_xlabel(), r"$\it{m/z}$ (Th)")
        self.assertEqual(self.plot.subplot1.get_ylabel(), "Charge")
        self.assertEqual([text.get_text() for text in self.plot.cbar.ax.get_yticklabels()], ["0", "%", "100"])

    def test_triples_detect_c_and_legacy_fortran_order(self):
        xgrid, ygrid = np.meshgrid(self.x, self.y, indexing="ij")
        for order, expected in (("C", self.values), ("F", self.values[:, ::-1])):
            with self.subTest(order=order):
                triples = np.column_stack([array.ravel(order=order) for array in (xgrid, ygrid, self.values)])
                self.plot.contourplot(dat=triples.tolist(), config=self.config, repaint=False)
                self.assertIsInstance(self.plot.subplot1.images[0], NonUniformImage)
                np.testing.assert_array_equal(self.plot.subplot1.images[0].get_array(), expected.T)
                np.testing.assert_array_equal(self.plot.data, triples)

    def test_explicit_order_and_square_root_scaling(self):
        self.config.intscale = "Square Root"
        self.plot.contourplot(config=self.config, xvals=self.x, yvals=self.y,
                              zgrid=self.values.ravel(order="F"), order="F")
        np.testing.assert_allclose(self.plot.subplot1.images[0].get_array(), np.sqrt(self.values[:, ::-1]).T)

    def test_matrix_log_scale_publication_title_and_custom_ticks(self):
        self.config.intscale = "Logarithmic"
        self.config.publicationmode = 1
        data = np.arange(1., 13.).reshape(3, 4)
        with patch("unidec.modules.plotting.plot2d.ud.fake_log", return_value=data * 2) as log:
            self.plot.contourplot(dat=data, config=self.config, title="Hidden", nticks=5,
                                  ticloc=[0, 2], ticlab=["first", "last"], normflag=0, normrange=[0, 30])
        np.testing.assert_array_equal(log.call_args.args[0], data)
        np.testing.assert_array_equal(self.plot.subplot1.images[0].get_array(), (data * 2).T)
        self.assertEqual(self.plot.subplot1.get_title(), "")
        self.assertIsInstance(self.plot.subplot1.xaxis.get_major_locator(), FixedLocator)
        self.assertEqual([tick.get_text() for tick in self.plot.subplot1.get_xticklabels()], ["first", "last"])
        self.assertEqual(self.plot.cbar.mappable.get_clim(), (0, 30))

    def test_sparse_grid_uses_triangulation_and_falls_back_to_rectangular_contours(self):
        axis = np.arange(10.)
        data = np.zeros((10, 10))
        data[5, 5] = 1
        with patch.object(Axes, "tricontourf", autospec=True, side_effect=Axes.tricontourf) as triangulate:
            self.plot.contourplot(xvals=axis, yvals=axis, zgrid=data, config=self.config, discrete=0)
        triangulate.assert_called_once()
        with patch.object(Axes, "tricontourf", side_effect=ValueError("triangulation unavailable")), \
                patch.object(Axes, "contourf", autospec=True, side_effect=Axes.contourf) as contour:
            self.plot.contourplot(xvals=axis, yvals=axis, zgrid=data, repaint=False)
        contour.assert_called_once()
        np.testing.assert_array_equal(contour.call_args.args[3], data.T)

    def test_discrete_fallback_uses_singleton_extent_and_kilodalton_axis(self):
        with patch("unidec.modules.plotting.plot2d.NonUniformImage", side_effect=ValueError("image unavailable")):
            self.plot.contourplot(xvals=[50_000.], yvals=np.array([2.]), zgrid=[[5]],
                                  config=self.config, test_kda=True, normflag=0, repaint=False)
        image = self.plot.subplot1.images[0]
        self.assertIsInstance(image, AxesImage)
        self.assertEqual(tuple(image.get_extent()), (49.5, 50.5, 1.5, 2.5))
        self.assertEqual(self.plot.subplot1.get_xlabel(), "Mass (kDa)")

    def test_native_charge_overlays_preserve_current_limits(self):
        self.plot.contourplot(xvals=self.x, yvals=self.y, zgrid=self.values, config=self.config)
        axis = self.plot.subplot1
        limits = axis.axis()
        for mode, width, shape, fills in (("mass", 0, 0, 0), ("mz", 1, 0, 1), ("mass", 1, 1, 6)):
            with self.subTest(mode=mode, shape=shape):
                before = len(axis.collections)
                self.plot.plot_native_z(1, "red", self.x, width=width, alpha=.5, shape=shape, mode=mode)
                self.assertEqual(len(axis.collections) - before, fills)
                np.testing.assert_allclose(axis.axis(), limits)
        self.assertEqual(self.plot.nativez, [[1, "red"]] * 3)
        with self.assertRaisesRegex(ValueError, "Invalid mode"):
            self.plot.plot_native_z(0, "red", self.x, mode="unknown")

    def test_histogram_counts_and_axis_settings(self):
        x = np.array([30_000., 31_000., 31_100.])
        y = np.array([1., 2., 2.])
        for config, repaint, ticks, test_kda in ((None, True, None, False), (self.config, False, 3, True)):
            with self.subTest(config=config):
                self.plot.hist2d(x, y, bins=2, config=config, title="Counts",
                                 repaint=repaint, nticks=ticks, test_kda=test_kda)
                self.assertEqual(self.plot.subplot1.get_title(), "Counts")
                self.assertEqual(self.plot.subplot1.collections[0].get_array().sum(), 3)
                self.assertTrue(self.plot.flag)
                if ticks:
                    self.assertIsInstance(self.plot.subplot1.xaxis.get_major_locator(), MaxNLocator)
                    self.assertEqual(self.plot.subplot1.get_xlabel(), "Mass (kDa)")
