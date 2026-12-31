"""Exercise the CD calibration window with synthetic ion events."""

from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import call, patch

import numpy as np

from tests._test_support import has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestCDCalibrationDialog(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from unidec.modules import CDCal
        from unidec.modules.unidecstructure import UniDecConfig

        cls.module = CDCal
        cls.config_type = UniDecConfig
        cls.wx = CDCal.wx
        cls.app = cls.wx.GetApp()
        if cls.app is None:
            cls.app = cls.wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.csv = Path(directory.name) / "calibration.csv"

    def write_csv(self, rows):
        self.csv.write_text("File Name,Mass (Da),Min Charge,Max Charge\n" + rows, encoding="utf-8")

    def window(self):
        frame = self.module.CDCalDialog(None)
        self.addCleanup(self.app.Yield)
        self.addCleanup(frame.Destroy)
        frame.initialize_interface(self.config_type())
        return frame

    def test_csv_selection_and_editable_rows(self):
        frame = self.window()
        rows = frame.masspanel.list
        self.assertIs(frame.masspanel.GetSizer().GetItem(0).GetWindow(), rows)
        frame.on_add(None)
        self.assertEqual(rows.GetItemText(0), "File Name")
        with patch.object(self.wx, "MessageBox") as message:
            frame.on_plot()
        self.assertIn("mass and charge range", message.call_args.args[0])

        self.write_csv("calibrant.csv,120,2,3\n")
        with patch.object(self.module.FileDialogs, "open_file_dialog", side_effect=[None, str(self.csv)]):
            frame.on_load_csv()
            self.assertEqual(rows.GetItemText(0), "File Name")
            frame.on_load_csv()
        self.assertEqual(rows.get_list(), [["calibrant.csv", 120., 2., 3.]])

        with patch.object(rows, "PopupMenu") as popup:
            frame.masspanel.list.on_right_click(None)
        popup.assert_called_once()
        rows.Select(0)
        rows.on_delete(None)
        self.assertEqual(rows.get_list(), [])
        rows.add_line("unused.csv")
        rows.clear_list()
        self.assertEqual(rows.GetItemCount(), 0)

    def test_plot_fits_both_slopes_and_skips_files_without_matching_ions(self):
        self.write_csv("empty.csv,120,2,3\nfirst.csv,120,2,2\nsecond.csv,120,3,3\n")
        frame = self.window()
        frame.load_csv(self.csv)
        frame.ctlmzwindow.SetValue("0.25")
        frame.ctlnoise.SetValue("1")
        frame.ctlsdmult.SetValue("2")
        engine = self.module.UniDecCD()
        engine.noise = 2.
        engine.config.adductmass = 1.
        events = {
            "empty.csv": [[10, 20]],
            "first.csv": [[61, 19], [61, 20], [61, 21]],
            "second.csv": [[41, 29], [41, 30], [41, 31]],
        }

        def open_events(path):
            engine.darray = np.array(events[path], dtype=float)

        with (
            patch.object(self.module, "UniDecCD", return_value=engine),
            patch.object(engine, "open_file", side_effect=open_events) as open_file,
        ):
            frame.on_plot()
        self.assertEqual(open_file.call_args_list, [call(path) for path in events])
        for control, plot, slope in ((frame.ctlfit, frame.plot, 10.), (frame.ctlfit2, frame.plot2, 5.)):
            self.assertAlmostEqual(float(control.GetValue()), slope)
            np.testing.assert_allclose(plot.subplot1.lines[0].get_xydata(), [[2, 2 * slope], [3, 3 * slope]])

    def test_invalid_settings_use_defaults_and_empty_selection_clears_slopes(self):
        frame = self.window()
        frame.masspanel.list.populate([["empty.csv", 120, 2, 2]])
        for control in (frame.ctlmzwindow, frame.ctlnoise, frame.ctlsdmult):
            control.SetValue("invalid")
        for control in (frame.ctlfit, frame.ctlfit2):
            control.SetValue("99")
        with patch.object(self.module, "UniDecCD") as create, patch.object(self.wx, "MessageBox") as message:
            engine = create.return_value
            engine.extract_intensities.return_value = ([], [])
            frame.on_plot()
        engine.extract_intensities.assert_called_once_with(120., 2., 2., window=25, noise_mult=0, sdmult=2)
        engine.get_fit.assert_not_called()
        self.assertIn("No calibration ions", message.call_args.args[0])
        self.assertEqual((frame.ctlfit.GetValue(), frame.ctlfit2.GetValue()), ("", ""))

    def test_single_charge_csv_calibration_recovers_slope(self):
        self.write_csv("calibrant.csv,120,2,2\n")
        extracts = np.array([[2., 19.], [2., 21.]])
        frame = self.window()
        frame.load_csv(str(self.csv))
        with patch.object(self.module.UniDecCD, "open_file") as open_file, \
                patch.object(self.module.UniDecCD, "extract_intensities", return_value=(extracts, extracts)):
            frame.on_plot(None)
        open_file.assert_called_once_with("calibrant.csv")
        self.assertAlmostEqual(float(frame.ctlfit.GetValue()), 10.)
