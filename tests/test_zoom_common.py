import unittest
from types import SimpleNamespace
from unittest.mock import Mock, patch

from matplotlib.collections import PathCollection
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import to_rgba
from matplotlib.figure import Figure
from matplotlib.patches import Circle, PathPatch, Polygon, Rectangle
from matplotlib.path import Path
import numpy as np

from unidec.modules.plotting.ZoomCommon import (
    GetMaxes, GetStart, ResetVisible, ZoomCommon, clip_all, set_clipping,
)
from unidec.modules.plotting.NoZoomSpan import NoZoomSpan
from unidec.modules.plotting.ZoomSpan import ZoomSpan


class TestZoomSpanInteraction(unittest.TestCase):
    def setUp(self):
        self.figure = Figure()
        self.canvas = FigureCanvasAgg(self.figure)
        self.axes = self.figure.add_subplot()
        self.axes.plot([-2, 0, 2, 4], [1, 3, 2, 5])
        self.axes.plot([-2, 0], [5, 6])

    def event(self, x, *, button=1, outside=False):
        return SimpleNamespace(inaxes=None if outside else self.axes, xdata=x, ydata=2, button=button)

    def test_drag_uses_zero_and_the_last_in_axes_position_on_release(self):
        select = Mock()
        move = Mock()
        zoom = ZoomSpan([self.axes], select, onmove_callback=move, minspan=0.5)
        zoom.release(self.event(2))
        zoom.press(self.event(3, button=3))
        self.assertIsNone(zoom.pressv)
        zoom.onmove(self.event(1))
        zoom.press(self.event(3))
        zoom.onmove(self.event(0))
        zoom.onmove(self.event(-1, outside=True))
        self.assertEqual(zoom.rect[0].get_width(), 3)
        move.assert_called_once_with(0, 3, [3, 6], 0, 0)
        zoom.release(self.event(None, outside=True))
        np.testing.assert_allclose(self.axes.get_xlim(), [0, 3])
        select.assert_not_called()
        zoom.press(self.event(0))
        zoom.onmove(self.event(3))
        zoom.release(self.event(3))
        select.assert_called_once_with(0, 3, [2], 0, 0)
        zoom.press(self.event(1))
        zoom.release(self.event(1.1))
        self.assertIsNone(zoom.pressv)
        zoom.press(self.event(1))
        zoom.release(self.event(1))
        np.testing.assert_allclose(self.axes.get_xlim(), [-2, 4])
        zoom.visible = False
        zoom.press(self.event(1))
        self.assertIsNone(zoom.pressv)

    def test_switching_canvases_replaces_rectangles_and_disconnects_callbacks(self):
        zoom = ZoomSpan([self.axes], None)
        rectangle = zoom.rect[0]
        zoom.new_axes([self.axes])
        self.assertNotIn(rectangle, self.axes.patches)
        self.assertEqual(len(self.axes.patches), 1)
        figure = Figure()
        FigureCanvasAgg(figure)
        other = figure.add_subplot()
        with patch.object(self.canvas, "mpl_disconnect", wraps=self.canvas.mpl_disconnect) as disconnect:
            zoom.new_axes([other])
        self.assertEqual(disconnect.call_count, 4)
        self.assertEqual(len(zoom.cids), 4)
        self.assertFalse(self.axes.patches)
        self.assertIn(zoom.rect[0], other.patches)
        zoom.zoomout()
        zoom.data_lims = [0, 0, 0, 0]
        zoom.zoomout()
        self.assertGreater(other.get_xlim()[1], 0)
        self.assertGreater(other.get_ylim()[1], 0)

    def test_blit_background_and_empty_line_data(self):
        select = Mock()
        move = Mock()
        zoom = ZoomSpan([self.axes], select, useblit=True, onmove_callback=move,
                        rectprops={"facecolor": "green"})
        zoom.new_axes([self.axes])
        zoom.update()
        self.canvas.draw()
        with patch.object(self.canvas, "restore_region", wraps=self.canvas.restore_region) as restore:
            zoom.update()
        restore.assert_called_once_with(zoom.background)
        self.axes.clear()
        zoom.press(self.event(0))
        zoom.onmove(self.event(2))
        zoom.release(self.event(2))
        select.assert_not_called()
        move.assert_not_called()
        self.axes.plot([], [])
        zoom.press(self.event(0))
        zoom.onmove(self.event(2))
        zoom.release(self.event(2))
        select.assert_called_once_with(0, 2, 0., 0, 0)


class TestZoomBounds(unittest.TestCase):
    def setUp(self):
        self.axes = Figure().add_subplot()

    def test_empty_and_all_missing_lines_use_axis_extents(self):
        np.testing.assert_allclose(GetMaxes(self.axes), [0, 0, 1, 1])
        self.axes.plot([], [])
        self.axes.plot([None, None], [2, 3])
        self.axes.update_datalim([[10, 20], [12, 23]])
        np.testing.assert_allclose(GetMaxes(self.axes), [10, 20, 12, 23])

    def test_single_negative_and_zero_point_has_nondegenerate_bounds(self):
        self.axes.plot([-2], [0])
        xmin, ymin, xmax, ymax = GetMaxes(self.axes)
        self.assertEqual((xmin, ymin), (-2, 0))
        self.assertGreater(xmax, xmin)
        self.assertGreater(ymax, ymin)

    def test_combines_lines_collections_patches_and_text(self):
        axes = self.axes
        line, = axes.plot([1, None, 3], [2, 900, 4])
        axes.scatter([2, 4], [-3, 10])
        axes.vlines(4, 5, 12)
        axes.add_patch(Rectangle((3, 0), 1, 15))
        axes.add_patch(Rectangle((10, 0), 0, 50))
        axes.add_patch(Polygon([[2, -7], [3, -6], [4, -7]]))
        axes.add_patch(Circle((30, 30), 1))
        axes.add_patch(PathPatch(Path([[3, 1], [4, 2]])))
        inside = axes.text(2, 20, "inside")
        outside = axes.text(6, 30, "outside")
        empty = axes.add_patch(Rectangle((10, 10), 1, 1))
        with patch.object(empty, "get_path", return_value=Path(np.empty((0, 2)))):
            np.testing.assert_allclose(GetMaxes(axes), [1, -7, 31, 31])
            np.testing.assert_allclose(GetMaxes(axes, 1.5, 4.5), [1.5, -7, 4.5, 20.2])
            np.testing.assert_allclose(GetMaxes(axes, 5, 7), [5, 30.3, 7, 30.30303])
        self.assertTrue(line.get_clip_on())
        self.assertFalse(inside.get_visible())
        self.assertTrue(outside.get_visible())
        ResetVisible(axes)
        self.assertTrue(inside.get_visible())

    def test_image_extent_and_empty_collection(self):
        self.axes.imshow([[1, 2], [3, 4]], extent=(2, 4, 6, 8))
        self.axes.scatter([], [])
        self.axes.vlines([], [], [])
        np.testing.assert_allclose(GetMaxes(self.axes), [2, 6, 4, 8])
        np.testing.assert_allclose(GetMaxes(self.axes, 4, 2), [2, 6, 4, 8])
        other = self.axes.figure.add_subplot(212)
        other.plot([0, 5], [3, 9])
        np.testing.assert_allclose(GetStart([self.axes, other]), [0, 3, 5, 9])
        self.axes.scatter([10], [12])
        np.testing.assert_allclose(GetMaxes(self.axes), [2, 6, 10, 12])

    def test_path_collection_with_data_vertices_is_not_treated_as_scatter(self):
        self.axes.add_collection(PathCollection([Path([[10, 20], [12, 24]])]))
        np.testing.assert_allclose(GetMaxes(self.axes), [10, 20, 12, 24])

    def test_clips_markers_and_can_clear_clipping(self):
        marker, = self.axes.plot([1, 2], [2, 3], marker="o")
        line, = self.axes.plot([1, 2], [3, 4])
        clip_all(self.axes)
        self.assertTrue(marker.get_clip_on())
        regular_bounds = line.get_clip_box().bounds
        set_clipping(self.axes)
        self.assertEqual(line.get_clip_box().bounds, regular_bounds)
        self.assertGreater(marker.get_clip_box().height, line.get_clip_box().height)
        self.axes.set_clip_on(False)
        set_clipping(self.axes)
        self.assertFalse(marker.get_clip_on())
        self.assertFalse(line.get_clip_on())


class TestZoomCommon(unittest.TestCase):
    def setUp(self):
        self.axes = Figure().add_subplot()
        self.zoom = ZoomCommon()
        self.zoom.axes = [self.axes]
        self.zoom.canvas = Mock(figure=self.axes.figure)

    def test_routes_events_only_while_parent_is_present(self):
        operations = (("on_newxy", "on_newxy", (1, 2)),
                      ("scans_selected", "on_scans_selected", (2, 3)),
                      ("left_click", "on_left_click", (3, 4)),
                      ("right_click", "on_right_click", (object(),)))
        for source, target, arguments in operations:
            self.zoom.parent = None
            getattr(self.zoom, source)(*arguments)
            self.zoom.parent = Mock()
            getattr(self.zoom, source)(*arguments)
            getattr(self.zoom.parent, target).assert_called_once_with(*arguments)
        self.assertTrue(self.zoom.get_active())
        self.zoom.set_active(False)
        self.assertFalse(self.zoom.get_active())

    def test_label_removal_and_toggle(self):
        self.zoom.parent = SimpleNamespace(labeltexts=[], labellines=[], repaint=Mock())
        self.zoom.label()
        self.zoom.canvas.draw.assert_not_called()
        self.axes.plot([0, 1, 2, 3, 4], [0, 2, 3, 1, 0])
        self.axes.set_xlim(10, 20)
        self.zoom.label(repaint=False)
        self.assertEqual(self.zoom.parent.labeltexts, [])
        self.axes.set_xlim(-1, 5)
        self.zoom.switch_label()
        self.zoom.parent.repaint.assert_called_once_with()
        self.zoom.label()
        self.assertIn("2", [text.get_text() for text in self.zoom.parent.labeltexts])
        detached_text = self.zoom.parent.labeltexts[0]
        detached_line = self.zoom.parent.labellines[0]
        detached_text.remove()
        detached_line.remove()
        self.zoom.kill_labels(repaint=False)
        self.assertIsNone(detached_text.axes)
        self.assertIsNone(detached_line.axes)
        self.assertTrue(self.zoom.parent.labeltexts)
        self.zoom.switch_label()
        self.zoom.kill_labels()
        self.assertEqual(self.axes.texts[:], [])
        self.assertEqual(self.axes.collections[:], [])

    def test_peak_detection_clamps_window_and_deduplicates_plateaus(self):
        data = np.column_stack((np.arange(8), [0, 3, 3, 1, 2, 0, 1, 5]))
        np.testing.assert_array_equal(self.zoom.peakdetect(data, window=2.5, threshold=1),
                                      [[1, 3], [7, 5]])

    def test_manual_limits_autoscaling_and_background(self):
        self.axes.plot([0, 1, 2, 3], [0, 2, 4, 9])
        self.zoom.set_manual(0, 3)
        np.testing.assert_allclose(self.axes.get_xlim(), [0, 3])
        np.testing.assert_allclose(self.zoom.yzoom, [2, 4])
        self.zoom.set_manual_y(1, 5)
        np.testing.assert_allclose(self.axes.get_ylim(), [1, 5])
        self.zoom.set_xlim(2, 2)
        self.zoom.set_ylim(2, 2, draw=False)
        np.testing.assert_allclose(self.axes.get_xlim(), [0, 3])
        np.testing.assert_allclose(self.axes.get_ylim(), [1, 5])
        with patch.object(self.axes, "set_xlim", side_effect=ValueError), \
                patch.object(self.axes, "set_ylim", side_effect=ValueError):
            self.zoom.set_xlim(0, 2, draw=False)
            self.zoom.set_ylim(0, 2)
        self.zoom.set_auto_ylim(0, 3, draw=False)
        self.zoom.update_background(None)
        self.zoom.canvas.copy_from_bbox.assert_called_once_with(self.axes.figure.bbox)
        self.assertIs(self.zoom.background, self.zoom.canvas.copy_from_bbox.return_value)
        self.zoom.useblit = False
        self.zoom.update_background(None)
        self.zoom.canvas.copy_from_bbox.assert_called_once()


class TestSpanHandlers(unittest.TestCase):
    def setUp(self):
        figure = Figure()
        self.canvas = FigureCanvasAgg(figure)
        self.axes = figure.add_subplot()
        self.axes.plot(range(5), [0, 4, 16, 36, 64])
        self.parent = Mock()
        self.onselect = Mock()
        self.onmove = Mock()

    def make_span(self, span_type, **kwargs):
        span = span_type([self.axes], self.onselect, parent=self.parent, useblit=True,
                         onmove_callback=self.onmove, **kwargs)
        self.canvas.draw()
        self.assertIsNotNone(span.background)
        return span

    def event(self, x, button=1, outside=False):
        return SimpleNamespace(xdata=x, ydata=None, button=button,
                               inaxes=None if outside else self.axes)

    def test_standard_span_filters_buttons_and_autoscales_y(self):
        span = self.make_span(ZoomSpan, minspan=3)
        label = self.axes.text(4, 60, "label")
        self.assertIsNone(span.press(self.event(3, button=3)))
        self.assertIsNone(span.pressv)

        self.assertIs(span.press(self.event(3)), False)
        self.assertTrue(span.rect[0].get_visible())
        self.assertIs(span.onmove(self.event(0.5)), False)
        self.parent.on_newxy.assert_called_once_with(0.5, None)
        self.onmove.assert_called_once_with(0.5, 3, [0], 0, 0)
        self.assertEqual(span.rect[0].get_x(), 0.5)
        self.assertEqual(span.rect[0].get_width(), 2.5)
        self.assertIsNone(span.release(self.event(0.5)))
        self.onselect.assert_not_called()

        span.press(self.event(3.5))
        self.assertIs(span.release(self.event(0.5)), False)
        self.assertEqual(self.axes.get_xlim(), (0.5, 3.5))
        self.assertEqual(self.axes.get_ylim(), (4, 36))
        self.onselect.assert_called_once_with(0.5, 3.5, [0], 0, 0)
        self.assertFalse(span.rect[0].get_visible())
        self.assertFalse(label.get_visible())
        self.assertIsNone(span.pressv)

        span.press(self.event(2))
        span.release(self.event(2))
        self.assertEqual(self.axes.get_xlim(), (0, 4))
        self.assertEqual(self.axes.get_ylim(), (0, 64 * 1.03))
        self.assertTrue(label.get_visible())

    def test_fixed_span_dispatches_scans_and_zooms_x_only(self):
        span = self.make_span(NoZoomSpan, minspan=0, zoombutton=3)
        self.assertEqual(span.rect[0].get_edgecolor(), to_rgba("blue", 0.2))
        original_x = self.axes.get_xlim()
        original_y = self.axes.get_ylim()

        span.press(self.event(3))
        span.onmove(self.event(1))
        self.onmove.assert_called_once_with(1, 3, [4], 0, 0)
        self.assertIs(span.release(self.event(None, outside=True)), False)
        self.parent.on_scans_selected.assert_called_once_with(1, 3)
        self.assertEqual(self.axes.get_xlim(), original_x)
        self.assertEqual(self.axes.get_ylim(), original_y)

        span.press(self.event(2))
        self.assertIsNone(span.release(self.event(2)))
        self.parent.on_scans_selected.assert_called_with(2, 2)
        self.assertEqual(span.rect[0].get_width(), 0.01)

        span.press(self.event(1, button=3))
        self.assertIs(span.release(self.event(3, button=3)), False)
        self.assertEqual(self.axes.get_xlim(), (1, 3))
        self.assertEqual(self.axes.get_ylim(), original_y)
        self.assertEqual(self.parent.on_scans_selected.call_count, 2)
        self.onselect.assert_not_called()

        span.press(self.event(2, button=3))
        span.release(self.event(2, button=3))
        self.assertEqual(self.axes.get_xlim(), (0, 4))
        self.assertEqual(self.axes.get_ylim(), (0, 64 * 1.03))

    def test_fixed_span_ignores_unpaired_release_and_short_zoom_drag(self):
        span = self.make_span(NoZoomSpan, minspan=1, zoombutton=3)
        original = self.axes.get_xlim()
        self.assertIsNone(span.release(self.event(2, button=3)))
        span.press(self.event(2, button=3))
        self.assertIsNone(span.release(self.event(2.5, button=3)))
        self.assertEqual(self.axes.get_xlim(), original)
        self.parent.on_scans_selected.assert_not_called()
