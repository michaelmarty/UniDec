from matplotlib.transforms import blended_transform_factory
from matplotlib.patches import Rectangle

from unidec.modules.plotting.ZoomCommon import *
from unidec.modules.plotting.ZoomSpan import _SpanSelector


class NoZoomSpan(_SpanSelector):
    """Select scan ranges, with optional x-axis zoom on a separate button."""

    _rectangle_defaults = dict(edgecolor="blue")

    def __init__(self, axes, onselect,
                 parent=None,
                 minspan=None,
                 useblit=False,
                 rectprops=None,
                 zoombutton=None,
                 onmove_callback=None):
        self.zoombutton = zoombutton
        super().__init__(axes, onselect, parent, minspan, useblit, rectprops, onmove_callback)

    def release(self, event):
        """Publish a scan range or zoom on the configured button."""
        if not self._finish_drag(event):
            return

        if event.xdata == self.pressv and event.button == self.zoombutton:
            self._reset_view()
            return

        vmin, vmax = self._span_bounds(event)
        span = vmax - vmin

        if self.zoombutton is None or event.button != self.zoombutton:
            print(vmin, vmax, span)
            self.scans_selected(vmin, vmax)
            if self.minspan is not None and span <= self.minspan:
                self.canvas.draw()
                for rect in self.rect:
                    rect.set_x(vmin)
                    rect.set_width(0.01)
                self.update()
                return
        elif event.button == self.zoombutton:
            print("Zooming")
            if self.minspan is not None and span < self.minspan:
                return

            for axes in self.axes:
                axes.set_xlim((vmin, vmax))
            self.canvas.draw()

        self.pressv = None
        return False
