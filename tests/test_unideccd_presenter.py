"""Exercise UniDecCD presenter dispatch and plot data."""

from importlib.util import find_spec
from pathlib import Path
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, create_autospec, call, patch

import numpy as np


@unittest.skipUnless(find_spec("wx"), "wxPython is not installed")
class TestUniDecCDPresenter(unittest.TestCase):
    def test_batch_prepares_each_opened_file_once(self):
        app = self.app
        app.eng.process_data.return_value = 1
        app.eng.harray = np.empty((0, 0))
        for name in ("makeplot1", "makeplot2", "makeplot3", "makeplot4",
                     "on_unidec_button", "on_pick_peaks", "on_export_params"):
            setattr(app, name, Mock(return_value=0))
        app.on_batch(batchfiles=[str(Path("data", "one.txt")), str(Path("data", "two.txt"))])
        self.assertEqual(app.eng.open_file.call_count, 2)
        self.assertEqual(app.eng.process_data.call_count, 2)
        self.assertEqual(app.on_unidec_button.call_count, 2)

    @classmethod
    def setUpClass(cls):
        from unidec import UniDecCD

        cls.cd = UniDecCD

    def setUp(self):
        self.app = self.cd.UniDecCDApp.__new__(self.cd.UniDecCDApp)
        self.app.top_path = None
        self.app.view = Mock()
        self.config = SimpleNamespace(confname="sample.conf", batchflag=0, minmz=None, maxmz=1200)
        self.data = SimpleNamespace()
        self.app.eng = create_autospec(self.cd.CDEng.UniDecCD, instance=True,
                                       config=self.config, data=self.data, farray=[1, 2, 3], pks=Mock())
        self.app.export_config = Mock()
        self.app.import_config = Mock()
        self.app.write_to_recent = Mock()
        self.app.warn = Mock()

    def test_startup_opens_explicit_and_command_line_paths(self):
        def construct(presenter, **kwargs):
            presenter.infile = kwargs.get("infile")
            presenter.on_open_file = Mock()

        with (
            patch.object(self.cd.CDEng, "UniDecCD") as engine,
            patch.object(self.cd.CDWindow, "CDMainwindow") as frame,
            patch.object(self.cd.UniDecPres, "__init__", autospec=True, side_effect=construct),
            patch.object(self.cd.UniDecPres, "read_recent", return_value=[]) as read,
            patch.object(self.cd.UniDecPres, "cleanup_recent_file"),
            patch.object(self.cd.UniDecPres, "on_load_default"),
            patch.object(self.cd.UniDecPres, "import_config"),
            patch.object(self.cd.UniDecPres, "start") as start,
        ):
            direct = str(Path("data", "direct.txt"))
            command = str(Path("data", "command.txt"))
            app = self.cd.UniDecCDApp(path=direct, infile=command, ignore_args=True)
            self.assertEqual(app.on_open_file.call_args_list,
                             [call("direct.txt", "data"), call("command.txt", "data")])
            self.assertIsNone(app.comparedata)
        self.assertEqual((engine.call_count, frame.call_count, read.call_count), (1, 1, 1))

    def test_refresh_and_batch_open_preserve_gui_limits(self):
        app = self.app
        app.on_dataprep_button = Mock()
        app.on_refresh()
        app.eng.open_file.assert_not_called()
        app.on_open_file("sample.txt", "data")
        path = str(Path("data", "sample.txt"))
        app.eng.open_file.assert_called_once_with(path, refresh=False)
        app.view.controls.ctlminmz.SetValue.assert_called_once_with("")
        app.view.controls.ctlmaxmz.SetValue.assert_called_once_with("1200")
        self.config.batchflag = 1
        app.on_refresh()
        app.eng.open_file.assert_called_with(path, refresh=True)
        self.assertEqual(app.view.controls.ctlminmz.SetValue.call_count, 1)
        self.assertEqual(app.on_dataprep_button.call_count, 1)

    def test_stori_reports_missing_converter_and_supports_cancel_and_conversion(self):
        app = self.app
        app.on_open_file = Mock()
        app.eng.convert_stori = None
        app.on_stori()
        app.warn.assert_called_once()
        app.eng.convert_stori = Mock(return_value="result.npz")
        with patch.object(self.cd.FileDialogs, "open_single_dir_dialog", side_effect=[None, "selected"]):
            app.on_stori()
            app.eng.convert_stori.assert_not_called()
            app.on_stori()
        app.on_stori(dirname="explicit")
        self.assertEqual(app.eng.convert_stori.call_args_list, [call("selected"), call("explicit")])
        app.on_open_file.assert_called_with(None, None, path="result.npz")

    def test_empty_histogram_mass_grid_and_kernel_skip_plotting(self):
        app = self.app
        app.eng.harray = app.eng.kernel = self.data.mzmassgrid = np.empty((0, 0))
        app.on_dataprep_button()
        app.makeplot1()
        app.make_mzmass_plot()
        app.plotkernel()
        app.eng.process_data.assert_called_once_with()
        app.view.plot1.contourplot.assert_not_called()
        app.view.plot5.contourplot.assert_not_called()

    def test_dataprep_translates_cd_result_only_for_batch(self):
        app = self.app
        for name in ("makeplot1", "makeplot2", "makeplot3", "makeplot4"):
            setattr(app, name, Mock())
        for batchflag in (0, 1, 2):
            for result in (0, 1):
                with self.subTest(batchflag=batchflag, result=result):
                    self.config.batchflag = batchflag
                    app.eng.process_data.return_value = result
                    app.eng.harray = [] if result == 0 else np.ones((2, 2))
                    expected = None if batchflag == 0 else (1 if result == 0 else 0)
                    self.assertEqual(app.on_dataprep_button(), expected)

    def test_histogram_mass_kernel_noise_and_native_charge_plots(self):
        app = self.app
        app.eng.mz, app.eng.ztab = np.array([400., 401., 402.]), np.array([2, 3])
        app.eng.harray = np.arange(6.).reshape(3, 2)
        app.eng.kernel = app.eng.harray
        app.eng.noise = 2
        app.eng.simp_convert.side_effect = lambda y: y / 2
        self.data.massdat = np.array([[800., 1.], [900., 2.]])
        self.data.data2 = np.column_stack((app.eng.mz, [1, 2, 3]))
        self.data.mzmassgrid = np.zeros((3, 2))
        self.data.zdat = np.array([[2, 3], [3, 4]])
        app.makeplot5 = Mock()
        app.makeplot1()
        np.testing.assert_array_equal(app.view.plot1.contourplot.call_args.kwargs["zgrid"], app.eng.harray.T)
        app.plotkernel()
        np.testing.assert_array_equal(app.view.plot1.contourplot.call_args.kwargs["zgrid"],
                                      np.roll(app.eng.kernel.T, (1, 1), axis=(0, 1)))
        app.plotnoise()
        np.testing.assert_array_equal(app.view.plot1.subplot1.plot.call_args.args[1], [1, 1, 1])
        app.makeplot3()
        np.testing.assert_array_equal(app.view.plot3.plotrefreshtop.call_args.args[0], [2, 3])
        app.make_mzmass_plot_continuous()
        self.assertFalse(app.view.plot5.contourplot.call_args.kwargs["discrete"])
        app.plot_native_z()
        app.plot_native_mz()
        np.testing.assert_array_equal(app.view.plot5.plot_native_z.call_args.args[2], [800, 900])
        self.assertEqual(app.view.plot1.plot_native_z.call_args.kwargs["mode"], "mz")

    def test_deconvolution_replot_and_batch_scoring_are_dispatched(self):
        app = self.app
        app.makeplot1 = Mock()
        app.makeplot2 = Mock()
        app.makeplot3 = Mock()
        app.makeplot4 = Mock()
        app.makeplot6 = Mock()
        app.eng.harray = np.ones((2, 2))
        app.on_dataprep_button()
        app.view.SetStatusText.assert_called_with("Data Length: 3", number=2)
        app.on_score = Mock(side_effect=[None, ValueError("score data")])
        app.on_unidec_button()
        app.eng.run_deconvolution.assert_called_once_with()
        app.view.SetStatusText.assert_called_with("Finished", number=5)
        app.on_replot()
        self.assertEqual(app.makeplot1.call_count, 3)
        app.on_pick_peaks()
        app.view.peakpanel.add_data.assert_called_once_with(app.eng.pks)
        self.config.batchflag = 1
        app.on_pick_peaks()
        app.view.peakpanel.add_data.assert_called_once()
        app.eng.pick_peaks.assert_called_with(calc_dscore=False)
        app.view.SetStatusText.assert_called_with("Scoring unavailable: score data", number=3)

    def test_peak_width_and_calibration_receive_active_config(self):
        app = self.app
        self.data.data2 = np.empty((0, 2))
        with patch.object(self.cd.peakwidthtools, "PeakTools2d") as widths:
            app.on_peak_width_tool()
            widths.assert_not_called()
            self.data.data2 = np.array([[400., 1.]])
            self.data.mzgrid = np.array([[400., 2., 1.]])
            app.on_peak_width_tool()
        dialog = widths.return_value
        self.assertIs(dialog.initialize_interface.call_args.args[-1], self.config)
        self.assertEqual(dialog.initialize_interface.call_args.kwargs, {"width_field": "zsig"})
        dialog.ShowModal.assert_called_once_with()
        app.import_config.assert_called_once_with(None)
        with patch.object(self.cd.CDCal, "CDCalDialog") as calibrate:
            app.on_calibrate()
        calibrate.return_value.initialize_interface.assert_called_once_with(self.config)

    def test_comparison_rejects_cancel_and_zip_then_scales_saved_and_processed_data(self):
        app = self.app
        self.data.massdat = np.array([[1000., 8.], [1100., 4.]])
        app.comparedata = None
        saved = np.array([[1000., 4.], [1100., 1.]])
        with patch.object(self.cd.wx, "FileDialog") as file_dialog, patch.object(self.cd.engine, "UniDec") as engine:
            dialog = file_dialog.return_value
            dialog.ShowModal.side_effect = [self.cd.wx.ID_CANCEL, self.cd.wx.ID_OK, self.cd.wx.ID_OK]
            dialog.GetFilename.side_effect = ["state.zip", "spectrum.txt"]
            dialog.GetDirectory.return_value = "data"
            engine.return_value.data.massdat = saved
            app.on_compare2()
            app.on_compare()
            engine.assert_not_called()
            app.on_compare()
        self.assertEqual(dialog.Destroy.call_count, 3)
        engine.return_value.open_file.assert_called_once_with("spectrum.txt", "data")
        engine.return_value.unidec_imports.assert_called_once_with()
        np.testing.assert_array_equal(app.view.plot2.plotadd.call_args.args[1], [8, 2])
        app.eng.unprocessed = np.array([[1000., 2.], [1100., 4.]])
        app.on_compare_proc()
        np.testing.assert_array_equal(app.view.plot2.plotadd.call_args.args[1], [4, 8])

    def test_smash_requires_control_and_uses_current_mz_limits(self):
        app = self.app
        app.view.plot1.subplot1.get_xlim.return_value = (400, 410)
        app.on_dataprep_button = Mock()
        with patch.object(self.cd.wx, "GetKeyState", side_effect=[False, True]):
            app.on_smash()
            app.on_dataprep_button.assert_not_called()
            app.on_smash()
        self.assertEqual(self.config.smashrange, (400, 410))
        app.on_dataprep_button.assert_called_once_with()
        self.assertIn("400 to 410", app.warn.call_args.args[0])

    def test_batch_dialog_cancel_empty_list_and_ordered_workflow(self):
        app = self.app
        stages = Mock()
        for name in ("on_open_file", "on_dataprep_button", "on_unidec_button", "on_pick_peaks", "on_export_params"):
            setattr(app, name, getattr(stages, name))
        stages.on_open_file.side_effect = lambda *_: self.assertEqual(self.config.batchflag, 2)
        stages.on_dataprep_button.return_value = 0
        stages.on_unidec_button.return_value = None
        with patch.object(self.cd.FileDialogs, "open_multiple_files_dialog", return_value=None):
            app.on_batch()
        app.on_batch(batchfiles=[])
        self.assertEqual(stages.mock_calls, [])
        paths = [str(Path("data", name)) for name in ("a.txt", "b.txt")]
        app.on_batch(flag=1, batchfiles=paths)
        self.assertEqual(stages.mock_calls, [
            step for name in ("a.txt", "b.txt") for step in (
                call.on_open_file(name, "data"), call.on_dataprep_button(None),
                call.on_unidec_button(None), call.on_pick_peaks(None), call.on_export_params(None),
            )
        ])
        self.assertEqual(self.config.batchflag, 0)
