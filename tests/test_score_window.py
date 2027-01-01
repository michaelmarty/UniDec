"""Tests for score figures, the score grid, and clipboard commands."""

from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np

from tests._test_support import has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestScoreWindow(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx
        from unidec.modules.isolated_packages import score_window

        cls.wx = wx
        cls.score = score_window
        cls.app = wx.GetApp()
        if cls.app is None:
            cls.app = wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def setUp(self):
        from matplotlib import pyplot as plt
        from unidec.modules import peakstructure

        self.plt = plt
        self.addCleanup(plt.close, "all")
        self.peaks = peakstructure.Peaks()
        self.peaks.add_peaks(np.array([[1500., 80.], [2000., 60.]]))
        self.peaks.uniscore = .65
        for peak, score in zip(self.peaks.peaks, (.5, .05)):
            peak.dscore = score
            peak.uscore, peak.mscore, peak.cs_score, peak.fscore, peak.lscore = .4, .6, .2, .7, .8
            peak.zstack = np.array([[peak.mass - 20, peak.mass, peak.mass + 20], [1., 3., 1.], [2., 4., 2.]])
            peak.zdist = np.array([[2., 1.], [3., .8]])
            peak.mdist = np.column_stack((peak.zstack[0], [1, 2, 1]))
            peak.mzstack = [np.array([[500., 0, .1], [501., 1, .9], [502., 0, .1]]), np.empty((0, 3))]
        self.eng = SimpleNamespace(
            pks=self.peaks, data=SimpleNamespace(
                ztab=np.array([2, 3]),
                data2=np.array([[500., 0], [501., 1], [502., 0]]),
                massdat=np.array([[1400., 0], [1500., 80], [2000., 60], [2100., 0]]),
            ),
        )

    def keep_frame(self, frame):
        self.addCleanup(self.app.Yield)
        self.addCleanup(frame.Destroy)
        return frame

    def make_frame(self):
        frame = self.keep_frame(self.score.ScoreFrame(None))
        frame.populate(self.peaks)
        return frame

    def test_table_populates_colors_and_refreshes_with_fewer_peaks(self):
        grid = self.make_frame().listctrl
        self.assertEqual(grid.GetNumberRows(), 3)
        self.assertEqual(grid.GetCellValue(2, 2), "5")
        self.assertEqual(grid.GetCellValue(0, 2), "DScore")
        self.assertEqual([grid.GetCellValue(1, c) for c in range(8)],
                         ["1500.0", "80.0", "50", "40", "60", "20", "70", "80"])
        self.assertEqual(grid.GetCellTextColour(1, 2), self.score.black_text)
        self.assertEqual(grid.GetCellTextColour(2, 2), self.score.white_text)
        self.peaks.peaks.pop()
        grid.populate(self.peaks)
        grid.populate(self.peaks)
        self.assertEqual(grid.GetNumberRows(), 2)
        grid.clear_list()
        self.assertEqual(grid.GetCellValue(1, 2), "")

    def test_copy_keyboard_single_cell_selection_and_unavailable_clipboard(self):
        grid = self.make_frame().listctrl
        grid.SetGridCursor(1, 2)
        copied = []
        clipboard = Mock()
        clipboard.Open.side_effect = [True, True, False]
        clipboard.SetData.side_effect = lambda data: copied.append(data.GetText())
        with patch.object(self.wx, "TheClipboard", clipboard), patch.object(self.wx, "MessageBox") as message:
            for ctrl, key in ((False, 67), (True, 65), (True, 67)):
                grid.OnKey(SimpleNamespace(ControlDown=lambda: ctrl, GetKeyCode=lambda: key))
            grid.SelectBlock(1, 0, 2, 2)
            grid.copy()
            grid.copy()
        self.assertEqual(copied, ["50\n", "1500.0\t80.0\t50\n2000.0\t60.0\t5\n"])
        self.assertEqual(clipboard.Close.call_count, 2)
        message.assert_called_once_with("Can't open the clipboard", "Error")

    def test_diagnostic_figures_annotate_both_peaks_and_save(self):
        from matplotlib.figure import Figure

        with patch.object(self.plt, "show") as show:
            self.score.score_plots(self.eng)
        show.assert_called_once()
        self.assertEqual(len(self.plt.get_fignums()), 2)
        fig = self.plt.gcf()
        self.assertIn("Peak Shape Score", fig.axes[1].get_title())
        np.testing.assert_allclose(fig.axes[2].lines[0].get_xdata(), [0, .5, 1])
        self.assertEqual(len(fig.axes[2].lines[2].get_xdata()), 0)

        with self.plt.rc_context(), TemporaryDirectory() as directory:
            fig = self.score.score_plots2(self.eng)
            self.assertEqual(fig.axes[1].get_xlabel(), "Mass (kDa)")
            self.assertEqual([text.get_text() for text in fig.axes[1].texts], ["50", "5", "UniScore=65"])
            np.testing.assert_allclose([text.get_position()[0] for text in fig.axes[1].texts[:2]], [1.5, 2])
            save = Figure.savefig
            with patch.object(Figure, "savefig", autospec=True,
                              side_effect=lambda figure, name: save(figure, Path(directory, name))):
                self.score.score_plots2(self.eng, save=True)
            for name, signature in (("Fig1.pdf", b"%PDF-"), ("Fig1.png", b"\x89PNG\r\n\x1a\n")):
                self.assertTrue(Path(directory, name).read_bytes().startswith(signature))

    def test_score_window_wrapper_populates_before_entering_event_loop(self):
        frames = set(self.wx.GetTopLevelWindows())
        with patch.object(self.wx, "App", return_value=self.app), patch.object(self.app, "MainLoop") as loop:
            self.score.score_window(self.eng)
        loop.assert_called_once()
        frame, = set(self.wx.GetTopLevelWindows()) - frames
        self.keep_frame(frame)
        self.assertEqual(frame.listctrl.GetCellValue(1, 2), "50")
