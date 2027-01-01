"""Exercise ion-mobility calibration and CCS extraction with wx controls."""

from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from tests._test_support import has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestIonMobilityWindows(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx
        from unidec.modules import IM_windows
        from unidec.modules.unidecstructure import UniDecConfig

        cls.wx = wx
        cls.windows = IM_windows
        cls.config_type = UniDecConfig
        cls.app = wx.GetApp()
        if cls.app is None:
            cls.app = wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def destroy(self, dialog):
        if dialog:
            dialog.Destroy()
        self.app.Yield()

    def tools_dialog(self):
        config = self.config_type()
        config.startz = 2
        config.endz = 3
        config.discreteplot = 1
        data = np.array([[mz, time, i] for i, (mz, time) in enumerate(
            [(100, 1), (100, 4), (200, 1), (200, 4)], start=1)])
        dialog = self.windows.IMTools(None)
        self.addCleanup(self.destroy, dialog)
        dialog.initialize_interface(data, config)
        return dialog

    def extract_dialog(self, *, with_peaks=True):
        config = self.config_type()
        config.startz = 2
        config.endz = 3
        config.discreteplot = 1
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        config.outfname = str(Path(folder.name) / "sample")
        grid = np.array([[1, 4, 2], [6, 0, 3]], dtype=config.dtype)
        peaks = SimpleNamespace(peaks=[SimpleNamespace(mass=1000)] if with_peaks else [])
        dialog = self.windows.IMToolExtract(None)
        self.addCleanup(self.destroy, dialog)
        dialog.initialize_interface(
            np.column_stack(([1000, 2000], grid.sum(axis=1))),
            np.column_stack(([100, 200, 300], grid.sum(axis=0))),
            grid, config, peaks,
        )
        return dialog

    def modal_result(self, dialog, callback):
        self.wx.CallAfter(callback, None)
        return dialog.ShowModal()

    def test_switches_calibration_fields_and_accepts_edited_parameters(self):
        dialog = self.tools_dialog()
        self.assertEqual(dialog.ctltwave.GetSelection(), 0)
        dialog.on_add(None)
        rows = dialog.masspanel.list
        rows.populate([[1800, 200], [1300, 120]])
        dialog.ctltwave.SetSelection(1)
        minimum_size = dialog.GetClientSize() + self.wx.Size(100, 100)
        with (
            patch.object(dialog.GetSizer(), "GetMinSize", return_value=minimum_size),
            patch.object(dialog, "SetClientSize") as resize,
        ):
            dialog.on_flip_twave(None)
        resize.assert_called_once_with(minimum_size)
        self.assertEqual(dialog.config.gasmass, self.windows.IM_TWAVE_GAS_MASS)
        self.assertEqual(rows.get_list(), [[1800, 200], [1300, 120]])
        dialog.ctltwave.SetSelection(0)
        dialog.on_flip_twave(None)
        self.assertEqual(dialog.config.gasmass, 4.002602)
        dialog.ctltwave.SetSelection(1)
        dialog.on_flip_twave(None)
        dialog.ctltwavecaltype.SetSelection(2)
        dialog.ctltcal1.SetValue("123")
        config = dialog.config
        self.assertEqual(self.modal_result(dialog, dialog.on_close), self.wx.ID_OK)
        self.assertEqual((config.twaveflag, config.tcal1), (3, 123))

    def test_predicts_charge_series_for_each_calibration_and_clips_off_axis(self):
        dialog = self.tools_dialog()
        dialog.masspanel.list.populate([[300, 200]])
        models = ("calc_linear_dt", "calc_twave_dt_log", "calc_twave_dt_linear", "calc_twave_dt_power")
        for mode, (model, times, expected) in enumerate(zip(
                models, ([2, 3], [6, 7], [-2, -1], [0, 2]), ([2, 3], [4, 4], [1, 1], [0, 2]))):
            with self.subTest(model=model):
                if mode == 1:
                    dialog.ctltwave.SetSelection(1)
                    dialog.on_flip_twave(None)
                if mode:
                    dialog.ctltwavecaltype.SetSelection(mode - 1)
                with patch.object(self.windows, model, side_effect=times) as calibration:
                    dialog.on_plot(None)
                self.assertEqual([call.args[:3] for call in calibration.call_args_list], [(300, 2, 200), (300, 3, 200)])
                line = dialog.plot.subplot1.lines[-1]
                np.testing.assert_allclose(line.get_xdata(), 300 / np.array([2, 3]) + dialog.config.adductmass)
                np.testing.assert_allclose(line.get_ydata(), expected)
        with patch.object(dialog, "get_from_gui"), patch("builtins.print") as output:
            dialog.config.twaveflag = 99
            dialog.on_plot(None)
        self.assertEqual(len(dialog.plot.subplot1.lines), 0)
        output.assert_any_call("Error: twaveflag value not supported. Value was:", 99)
        config = dialog.config
        dialog.ctltcal1.SetValue("12345")
        self.assertEqual(self.modal_result(dialog, dialog.on_close_cancel), self.wx.ID_CANCEL)
        self.assertNotEqual(config.tcal1, 12345)

    def test_extracts_total_and_charge_specific_ccs_and_accepts_selection(self):
        dialog = self.extract_dialog()
        config = dialog.config
        rows = dialog.masspanel.list
        self.assertEqual(dialog.ctlzout.GetStringSelection(), "All")
        self.assertEqual(rows.get_list(), [[1000, 200]])
        np.testing.assert_allclose(dialog.plot2.subplot1.lines[0].get_ydata(), [1, 4 / 7, 5 / 7])
        np.testing.assert_allclose(dialog.plot2.subplot1.lines[1].get_ydata(), [1 / 4, 1, 1 / 2])
        grid = np.array([[0, 0, 3], [0, 2, 0]], dtype=config.dtype)
        grid.tofile(config.output_file("zout_2.bin"))
        dialog.ctlzout.SetStringSelection("2")
        dialog.on_plot(None)
        self.assertEqual(rows.get_list(), [[1000, 300]])
        np.testing.assert_allclose(dialog.plot2.subplot1.lines[0].get_ydata(), [0, 2 / 3, 1])
        np.testing.assert_allclose(dialog.plot2.subplot1.lines[1].get_ydata(), [0, 0, 1])
        dialog.ctlzout.SetStringSelection("3")
        self.assertEqual(self.modal_result(dialog, dialog.on_close), self.wx.ID_OK)
        self.assertEqual(config.zout, 3)

    def test_empty_and_zero_intensity_ccs_lists_and_cancel(self):
        dialog = self.extract_dialog(with_peaks=False)
        config = dialog.config
        rows = dialog.masspanel.list
        self.assertEqual(rows.get_list(), [])
        dialog.on_add(None)
        rows.add_line(2000)
        rows.Select(0)
        with patch.object(self.windows, "show_delete_menu") as menu:
            rows.on_right_click(None)
        menu.assert_called_once_with(rows)
        rows.on_delete(None)
        self.assertEqual(rows.get_list(), [[2000, 0]])
        rows.clear_list()
        rows.add_line(2000)
        np.zeros((2, 3), dtype=config.dtype).tofile(config.output_file("zout_2.bin"))
        dialog.ctlzout.SetStringSelection("2")
        dialog.on_plot(None)
        for line in dialog.plot2.subplot1.lines:
            np.testing.assert_array_equal(line.get_ydata(), [0, 0, 0])
        config.zout = -1
        self.assertEqual(self.modal_result(dialog, dialog.on_close_cancel), self.wx.ID_CANCEL)
        self.assertEqual(config.zout, -1)

    def test_im_tools_switches_cell_types_in_place(self):
        from unittest.mock import patch

        with patch.object(self.wx, "App", return_value=self.app):
            import numpy as np
            import wx

            from unidec.modules.IM_windows import IMTools
            from unidec.modules.unidecstructure import UniDecConfig

            app = self.app
            dialog = IMTools(None)
            try:
                config = UniDecConfig()
                config.volt = 42.5
                config.tcal1 = 0.25
                data = np.array([(mz, dt, mz - 399 + dt) for mz in (400, 401, 402) for dt in (1, 2, 3)])
                dialog.initialize_interface(data, config)
                dialog.Show()
                app.Yield()

                selector = dialog.ctltwave
                plot = dialog.plot
                axes = plot.subplot1
                line, = axes.plot([400, 401], [1, 2])
                species = dialog.masspanel.list
                species.populate([[1000, 200]])
                species.Select(0)
                gas_control = dialog.ctlgasmass
                assert dialog.ctlvolt.GetValue() == "42.5"
                for selection, gas_mass in ((1, 28.0134), (0, 4.002602)):
                    selector.SetSelection(selection)
                    event = wx.CommandEvent(wx.EVT_RADIOBOX.typeId, selector.GetId())
                    event.SetEventObject(selector)
                    event.SetInt(selection)
                    assert selector.GetEventHandler().ProcessEvent(event)
                    app.Yield()

                    assert dialog.ctltwave is selector and selector.GetSelection() == selection
                    assert dialog.plot is plot and plot.subplot1 is axes and line in axes.lines
                    assert dialog.masspanel.list is species and species.get_list() == [[1000.0, 200.0]]
                    assert species.IsSelected(0)
                    assert dialog.twave == bool(selection) and config.twaveflag == selection
                    assert config.gasmass == gas_mass and dialog.ctlgasmass.GetValue() == str(gas_mass)
                    assert dialog.ctlgasmass is not gas_control
                    gas_control = dialog.ctlgasmass
                    if selection:
                        assert dialog.ctltcal1.GetValue() == "0.25"
                        assert dialog.ctltwavecaltype.GetStringSelection() == config.twavedict[1]
                    else:
                        assert dialog.ctlvolt.GetValue() == "42.5"
            finally:
                dialog.Destroy()
                app.Yield()
