"""Rectangle and span selection through Matplotlib and the wx key state."""

from importlib.util import find_spec
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
import numpy as np

from tests._test_support import has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestZoomBox(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from unidec.modules.plotting import ZoomBox

        cls.module = ZoomBox

    def setUp(self):
        self.figure = Figure()
        self.canvas = FigureCanvasAgg(self.figure)
        self.axes = self.figure.subplots(2)
        for axes in self.axes:
            axes.plot([0, 2, 5, 10], [0, 4, 10, 20])
        self.parent = Mock(labeltexts=[], labellines=[])
        self.keys = set()
        key_state = patch.object(self.module.wx, "GetKeyState", side_effect=lambda key: key in self.keys)
        self.addCleanup(key_state.stop)
        key_state.start()

    def zoom(self, **kwargs):
        options = dict(onselect=None, parent=self.parent, data_lims=(0, 0, 10, 20), button=1, pad=0)
        return self.module.ZoomBox(self.axes, **(options | kwargs))

    def event(self, x, y, button=1, outside=False, pixels=None):
        px, py = pixels if pixels is not None else (x, y)
        return SimpleNamespace(inaxes=None if outside else self.axes[0], xdata=x, ydata=y,
                               x=px, y=py, button=button)

    def drag(self, zoom, start, end):
        zoom.press(start)
        zoom.onmove(end)
        zoom.release(end)

    def test_reverse_box_updates_linked_axes_and_reports_nearest_samples(self):
        selected, moved = Mock(), Mock()
        self.axes[0].plot([3, 8], [30, 80])
        self.axes[0].plot([], [])
        zoom = self.zoom(onselect=selected, onmove_callback=moved, useblit=True, parent=None)
        self.drag(zoom, self.event(7, 14), self.event(2, 0))
        for axes in self.axes:
            self.assertEqual(axes.get_xlim(), (2, 7))
            self.assertEqual(axes.get_ylim(), (0, 14))
        selected.assert_called_once_with(2, 7, [4, 30], 0, 14)
        moved.assert_called_once_with(2, 7, [4, 30], 0, 14)
        self.assertTrue(all(not rect.get_visible() for rect in zoom.to_draw))
        zoom.zoomout()
        self.assertEqual(self.axes[1].get_xlim(), (0, 10))
        self.assertEqual(self.axes[1].get_ylim(), (0, 20))

    def test_press_guards_and_right_click_dispatch(self):
        zoom = self.zoom()
        zoom.set_active(False)
        zoom.press(self.event(2, 2))
        zoom.set_active(True)
        lock_owner = object()
        self.canvas.widgetlock(lock_owner)
        zoom.press(self.event(2, 2))
        self.canvas.widgetlock.release(lock_owner)
        zoom.press(self.event(None, None, outside=True))
        zoom.press(self.event(2, 2, button=2))
        right = self.event(2, 2, button=3)
        zoom.press(right)
        self.parent.on_right_click.assert_called_once_with(right)
        zoom.release(self.event(2, 2))
        zoom.onmove(self.event(2, 2))
        self.assertIsNone(zoom.eventpress)
        zoom.press(self.event(2, 2))
        self.assertTrue(zoom.ignore(self.event(None, None, outside=True)))
        self.assertTrue(zoom.ignore(self.event(3, 3, button=2)))
        zoom.onmove(self.event(3, 3, button=2))
        zoom.release(self.event(3, 3, button=2))
        self.assertTrue(zoom.buttonDown)

    def test_click_resets_single_axis_and_control_dispatches_without_reset(self):
        zoom = self.zoom(smash=1, pad=0.05)
        click = self.event(2, 4)
        zoom.set_xlim(1, 8, draw=False)
        zoom.press(click)
        zoom.release(click)
        self.parent.on_left_click.assert_not_called()
        self.assertEqual(self.axes[0].get_xlim(), (-0.5, 10.5))
        zoom.press(click)
        zoom.release(click)
        self.parent.on_left_click.assert_called_once_with(2, 4)
        self.keys.add(self.module.wx.WXK_CONTROL)
        zoom.set_xlim(1, 8, draw=False)
        zoom.press(click)
        zoom.release(click)
        self.assertEqual(self.axes[0].get_xlim(), (1, 8))
        self.assertEqual(self.parent.on_left_click.call_count, 2)
        other = self.zoom(button=[2])
        middle = self.event(2, 4, button=2)
        other.press(middle)
        other.release(middle)
        self.assertIsNone(other.eventpress)

    def test_outside_release_clamps_last_drag_position_and_compare_tracks_points(self):
        zoom = self.zoom()
        start, outside = self.event(2, 4), self.event(None, None, outside=True)
        zoom.press(start)
        zoom.onmove(self.event(12, 25))
        zoom.release(outside)
        self.assertEqual(self.axes[0].get_xlim(), (2, 10))
        self.assertEqual(self.axes[0].get_ylim(), (4, 20))
        zoom.comparemode = True
        self.drag(zoom, start, self.event(3, 6))
        zoom.press(start)
        zoom.onmove(self.event(4, 8))
        zoom.release(outside)
        self.assertEqual(zoom.comparexvals, [2, 3, 2, 4])
        self.assertEqual(zoom.compareyvals, [4, 6, 4, 8])

    def test_span_rescales_y_and_minimum_dimensions_cancel_drags(self):
        zoom = self.zoom(onmove_callback=Mock())
        for y in (4.1, 4):
            self.drag(zoom, self.event(1, 4), self.event(6, y))
            self.assertEqual(zoom.to_draw[0].get_height(), 0)
            self.assertEqual(self.axes[0].get_xlim(), (1, 6))
            self.assertLess(self.axes[0].get_ylim()[1], 20)
            zoom.zoomout()
        for limits in (dict(minspanx=6), dict(minspany=10), dict(minspanx=1, minspany=1)):
            with self.subTest(limits=limits):
                zoom = self.zoom(**limits)
                self.drag(zoom, self.event(2, 3), self.event(5, 9))
                expected = (2, 5) if limits.get("minspanx") == 1 else (0, 10)
                self.assertEqual(self.axes[0].get_xlim(), expected)
                self.assertIsNone(zoom.eventpress)
        zoom = self.zoom()
        self.drag(zoom, self.event(0, 2), self.event(0, 5))
        self.assertEqual(self.axes[0].get_xlim(), (0, 0.000001))

    def test_pixel_drag_and_degenerate_initial_limits(self):
        zoom = self.zoom(spancoords="pixels", button=None, data_lims=(10, 20, 0, 0),
                         rectprops={"edgecolor": "cyan"})
        self.drag(zoom, self.event(1, 2, pixels=(10, 20)), self.event(2, 4, pixels=(30, 40)))
        self.assertEqual(self.axes[0].get_xlim(), (10, 30))
        self.assertEqual(self.axes[1].get_ylim(), (20, 40))
        zoom.zoomout()
        self.assertEqual(self.axes[0].get_xlim(), (0, 10))
        zoom.data_lims = (2, 3, 2, 3)
        zoom.initialize()
        np.testing.assert_allclose(self.axes[0].get_xlim(), (2, 2.0002))
        zoom.zoomout()
        np.testing.assert_allclose(self.axes[0].get_ylim(), (3, 3.03))
        zoom.data_lims = (0, 0, 0, 0)
        zoom.initialize()
        zoom.zoomout()
        np.testing.assert_allclose(self.axes[0].get_ylim(), (3, 3.03))

    def test_rebinding_replaces_patches_disconnects_canvas_and_updates_background(self):
        zoom = self.zoom(data_lims=None, useblit=True)
        old_cids = zoom.cids.copy()
        zoom.update()
        zoom.new_axes(self.axes)
        self.assertEqual(zoom.cids, old_cids)
        self.assertEqual([len(ax.patches) for ax in self.axes], [1, 1])
        other_figure = Figure()
        other_canvas = FigureCanvasAgg(other_figure)
        new_axes = other_figure.subplots()
        zoom.new_axes([new_axes])
        self.assertIs(zoom.canvas, other_canvas)
        self.assertEqual([len(ax.patches) for ax in self.axes], [0, 0])
        for cid in old_cids:
            self.assertTrue(all(cid not in callbacks for callbacks in self.canvas.callbacks.callbacks.values()))
        other_canvas.draw()
        self.assertIsNotNone(zoom.background)
        zoom.update()

    def test_swoop_modifiers_and_curve_replacement(self):
        self.parent.draw_mz_curve.side_effect = lambda values: (Mock(), values)
        for key, expected in ((self.module.wx.WXK_SHIFT, [5, 4, 2, 1.5]),
                              (self.module.wx.WXK_ESCAPE, [20 / 3.5, 3.5, 2, 1])):
            zoom = self.zoom(swoop=True)
            self.keys = {key}
            start, end = self.event(5, 4), self.event(8, 6)
            zoom.press(start)
            zoom.onmove(self.event(4, 5))
            previous = zoom.mzcurve
            zoom.onmove(end)
            previous.remove.assert_called_once()
            zoom.release(end)
            np.testing.assert_allclose(self.parent.on_swoop_drag.call_args.args[0], expected)
            self.assertIsNone(zoom.eventpress)
        self.keys.clear()
        self.drag(zoom, self.event(5, 4), self.event(6, 6))
        self.assertEqual(self.parent.on_swoop_drag.call_count, 2)

        self.keys.add(self.module.wx.WXK_ESCAPE)
        inactive_swoop = self.zoom()
        self.drag(inactive_swoop, self.event(3, 4), self.event(4, 7))
        self.assertIsNone(inactive_swoop.sarray)

    def test_callback_on_empty_artist_returns_zero_and_empty_axes_emit_nothing(self):
        for line in list(self.axes[0].lines):
            line.remove()
        moved, selected = Mock(), Mock()
        zoom = self.zoom(onselect=selected, onmove_callback=moved)
        self.drag(zoom, self.event(2, 4), self.event(5, 8))
        moved.assert_not_called()
        selected.assert_not_called()
        self.axes[0].plot([], [])
        zoom.zoomout()
        self.drag(zoom, self.event(2, 4), self.event(5, 8))
        moved.assert_called_once_with(2, 5, 0.0, 4, 8)
        selected.assert_called_once_with(2, 5, 0.0, 4, 8)
