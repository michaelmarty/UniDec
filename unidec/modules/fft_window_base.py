"""Shared figure export and annotation handlers for the FFT windows."""

import os

import wx

from unidec.modules import miscwindows


class FFTWindowBase(wx.Frame):
    def on_save_fig(self, e):
        """Save populated FFT figures as PNG files."""
        self._save_figures(e, "png")

    def on_save_fig_pdf(self, e):
        """Save populated FFT figures as PDF files."""
        self._save_figures(e, "pdf")

    def _save_figures(self, e, extension):
        for index, plot in enumerate((self.plot1, self.plot2, self.plot3, self.plot4), start=1):
            if plot.flag:
                path = os.path.join(self.directory, f"FFTFigure{index}.{extension}")
                plot.on_save_fig(e, path)

    def on_add_line(self, e):
        """Prompt for a mass difference and draw a horizontal line on plot 2."""
        dialog = miscwindows.SingleInputDialog(self)
        dialog.initialize_interface(title="Add Line", message="Add Line at Value: ")
        dialog.ShowModal()

        try:
            value = float(dialog.value)
            axes = self.plot2.subplot1
            xlim = axes.get_xlim()
            axes.plot(xlim, (value, value), color=self.plot2.tickcolor)
            self.plot2.repaint()
            print(xlim, value)
        except Exception as error:
            print("Failed: ", dialog.value, error)
