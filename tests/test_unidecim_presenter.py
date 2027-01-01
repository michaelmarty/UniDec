"""Test UniDec IM data routing, projections, and extraction controls."""

from importlib.util import find_spec
import os
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, create_autospec, call, patch

import numpy as np


@unittest.skipUnless(find_spec("wx"), "wxPython is not installed")
class TestUniDecIMPresenter(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from unidec import UniDecIM

        cls.im = UniDecIM

    def setUp(self):
        self.app = self.im.UniDecIMApp.__new__(self.im.UniDecIMApp)
        self.app.view = Mock()
        self.config = Mock(confname="im.conf", filetype=0, batchflag=0, compressflag=0, mzbins=.5, cmap="viridis")
        mz, dt = np.meshgrid([400., 401.], [5., 6., 7.], indexing="ij")
        self.data = SimpleNamespace(
            data3=np.column_stack((mz.ravel(), dt.ravel(), np.arange(6.))),
            ztab=np.arange(2, 6),
            mztgrid=np.arange(24.).reshape(2, 3, 4),
            massdat=np.array([[800., 1.], [900., 2.]]),
            ccsdata=np.array([[100., 1.], [120., 2.], [140., 3.]]),
            massccs=np.arange(6.).reshape(2, 3),
            massgrid=np.arange(8.),
            ccsz=np.arange(12.).reshape(4, 3),
        )
        self.app.eng = create_autospec(self.im.IMEng.UniDecIM, instance=True,
                                       config=self.config, data=self.data, pks=Mock())

    def test_startup_fills_default_bins_but_preserves_saved_bins_and_open_path(self):
        im = self.im
        app = self.app
        app.infile = None
        app.on_open_file = Mock()
        eng = app.eng
        with (
            patch.object(im.IMEng, "UniDecIM", return_value=eng) as create,
            patch.object(im.IM_mainwindow, "IMMainwindow"),
            patch.object(im.UniDecIMApp, "read_recent", return_value=[]),
            patch.object(im.UniDecIMApp, "cleanup_recent_file"),
            patch.object(im.UniDecIMApp, "on_load_default"),
        ):
            self.config.mzbins = 0
            app.init()
            self.assertEqual(self.config.mzbins, im.IM_MZ_BINS)
            app.on_open_file.assert_not_called()
            self.config.mzbins = .75
            app.init(path=os.path.join("data", "triplets.txt"))
        self.assertEqual(self.config.mzbins, .75)
        create.assert_called_with(ignore_args=True)
        app.on_open_file.assert_called_once_with("triplets.txt", "data")

    def test_configuration_formats_preserve_im_mode_and_update_history(self):
        app = self.app
        app.import_config("settings.conf")
        self.config.config_import.assert_called_once_with("settings.conf")
        self.config.write_hdf5.assert_not_called()
        self.config.filetype = 1
        app.import_config("settings.hdf5")
        self.config.read_hdf5.assert_called_once_with("settings.hdf5")
        self.config.write_hdf5.assert_called_once_with()
        app.export_config("saved.conf")
        self.config.config_export.assert_called_once_with("saved.conf")
        app.export_config("saved.hdf5")
        self.config.write_hdf5.assert_called_with("saved.hdf5")
        app.export_config()
        self.assertEqual(self.config.imflag, 1)
        self.assertEqual(app.eng.update_history.call_count, 5)
        self.assertEqual(app.view.import_config_to_gui.call_count, 2)
        self.assertEqual(app.view.export_gui_to_config.call_count, 3)

    def test_open_updates_drift_limits_only_for_nonempty_interactive_data(self):
        with patch.object(self.im.UniDecMSApp, "on_open_file") as parent:
            self.app.on_open_file("triplets.txt", "data", skipengine=True, refresh=True)
            parent.assert_called_once_with("triplets.txt", directory="data", skipengine=True, refresh=True)
            self.config.batchflag = 1
            self.app.on_open_file("triplets.txt")
            self.config.batchflag = 0
            self.data.data3 = np.empty((0, 3))
            self.app.on_open_file("empty.txt")
        self.app.view.controls.ctlmindt.SetValue.assert_called_once_with("5.0")
        self.app.view.controls.ctlmaxdt.SetValue.assert_called_once_with("7.0")

    def test_raw_open_handles_canceled_dialog_failed_conversion_and_use_of_binning(self):
        from unidec.modules.isolated_packages import FileDialogs

        app = self.app
        app.on_open_file = Mock()
        app.eng.raw_process.side_effect = [(None, None), ("converted.txt", "results")]
        with patch.object(FileDialogs, "open_single_dir_dialog", side_effect=[None, "chosen.raw"]):
            app.on_raw_open()
            app.eng.raw_process.assert_not_called()
            app.on_raw_open()
        app.on_open_file.assert_not_called()
        self.config.compressflag = 1
        app.on_raw_open(dirname="binned.raw")
        self.assertEqual(app.eng.raw_process.call_args_list, [
            call(os.path.abspath("chosen.raw"), True, binsize="0"),
            call(os.path.abspath("binned.raw"), True, binsize="0.5"),
        ])
        app.on_open_file.assert_called_once_with("converted.txt", "results")

    def test_im_plots_use_ccs_charge_grid_and_work_if_color_plot_fails(self):
        app = self.app
        app.makeplot2 = Mock()
        app.makeplot3 = Mock()
        app.makeplot5 = Mock()
        self.config.batchflag = 1
        app.make_im_plots()
        app.makeplot2.assert_not_called()
        app.makeplot1(intthresh=True, imfit=False)
        app.eng.makeplot1im.assert_not_called()
        self.config.batchflag = 0
        app.view.plot3color.make_color_plot.side_effect = ValueError("color grid")
        app.after_unidec_run()
        app.eng.makeplot1im.assert_called_once_with(
            plot1im=app.view.plot1im, plot1fit=app.view.plot1fit, imfit=True,
        )
        grid = app.view.plot5ccsz.contourplot.call_args.args[0]
        np.testing.assert_array_equal(grid[:, 0], np.repeat(self.data.ztab, 3))
        np.testing.assert_array_equal(grid[:, 1], np.tile(self.data.ccsdata[:, 0], 4))
        np.testing.assert_array_equal(grid[:, 2], self.data.ccsz.ravel())
        app.view.plot4.clear_plot.assert_called_once_with()
        app.view.plot6.clear_plot.assert_called_once_with()
        app.view.peakpanel.clear_list.assert_called_once_with()

    def test_native_ccs_overlay_uses_plot_scale_and_skips_empty_mass_data(self):
        app = self.app
        app.view.plot5mccs.kdnorm = 1000
        self.config.gasmass = 4.002602
        app.on_plot_nativeccs()
        x, ccs = app.view.plot5mccs.subplot1.plot.call_args.args
        np.testing.assert_allclose(x, [0.8, 0.9])
        np.testing.assert_allclose(ccs, [self.im.IM_func.calc_native_ccs(m, self.config.gasmass)
                                         for m in (800., 900.)])
        self.data.massdat = np.empty((0, 2))
        app.on_plot_nativeccs()
        app.view.plot5mccs.repaint.assert_called_once_with()

    def test_replot_regenerates_both_cube_faces_only_after_initial_draw(self):
        app = self.app
        app.make_im_plots = Mock()
        app.makeplot4 = Mock()
        app.makeplot6 = Mock()
        app.view.plot9.flag = False
        app.view.plot10.flag = True
        app.on_replot()
        app.view.plot9.cubeplot.assert_not_called()
        app.view.plot9.flag = True
        app.view.plot10.flag = False
        app.on_replot()
        app.view.plot9.cubeplot.assert_not_called()
        app.view.plot10.flag = True
        app.on_replot()
        input_cube = app.view.plot9.cubeplot.call_args.args
        for offset, axis in enumerate((2, 1, 0), start=3):
            np.testing.assert_array_equal(input_cube[offset], self.data.mztgrid.sum(axis=axis))
        output_cube = app.view.plot10.cubeplot.call_args.args
        np.testing.assert_array_equal(output_cube[3], self.data.massccs)
        np.testing.assert_array_equal(output_cube[4], self.data.massgrid.reshape(2, 4))
        np.testing.assert_array_equal(output_cube[5], self.data.ccsz.T)
        app.view.plot9.cubeplot.side_effect = ValueError("raw grid")
        app.view.plot10.cubeplot.side_effect = ValueError("processed grid")
        app.make_cube_plot()
        self.assertEqual(app.view.plot10.cubeplot.call_count, 2)

    def test_im_tools_reload_config_only_on_acceptance(self):
        app = self.app
        app.import_config = Mock()
        app.export_config = Mock()
        with patch.object(self.im.IM_wind, "IMTools") as tool:
            tool.return_value.ShowModal.side_effect = [self.im.wx.ID_OK, self.im.wx.ID_CANCEL]
            app.on_im_tools()
            app.import_config.assert_called_once_with(None)
            app.on_im_tools()
            self.assertIs(tool.return_value.initialize_interface.call_args.args[0], self.data.data3)
            self.data.data3 = np.empty((0, 3))
            app.on_im_tools()
        self.assertEqual(tool.call_count, 2)
        self.assertEqual(app.export_config.call_count, 4)
        app.import_config.assert_called_once_with(None)

    def test_extraction_resets_zout_after_success_and_native_failure(self):
        app = self.app
        app.export_config = Mock()
        with (
            patch.object(self.im.run_binary, "unidec_call") as native,
            patch.object(self.im.IM_wind, "IMToolExtract") as tool,
        ):
            native.side_effect = lambda config: self.assertEqual(config.zout, -1)
            app.on_im_extract()
            self.assertEqual(self.config.zout, 0)
            app.export_config.assert_called_once_with("im.conf")
            self.assertIs(tool.return_value.initialize_interface.call_args.args[2], self.data.massccs)
            tool.return_value.ShowModal.assert_called_once_with()
            native.side_effect = RuntimeError("native failed")
            with self.assertRaisesRegex(RuntimeError, "native failed"):
                app.on_im_extract()
            self.assertEqual(self.config.zout, 0)
            self.data.ccsdata = np.empty((0, 2))
            app.on_im_extract()
        self.assertEqual(native.call_count, 2)
        tool.assert_called_once()

    def test_report_routes_and_drift_modes(self):
        app = self.app
        app.on_pdf_report("menu")
        app.view.on_save_figure_pdf.assert_called_once_with("menu")
        app.on_gen_html_report()
        plots = app.eng.gen_html_report.call_args.kwargs["plots"]
        self.assertEqual(plots[0], [app.view.plot4, app.view.plot2])
        self.assertEqual(plots[-1], [app.view.plot9, app.view.plot10])
        self.assertEqual(len(plots), 7)
        self.config.twaveflag = 0
        app.on_flip_twave(0)
        self.assertEqual(self.config.gasmass, 4.002602)
        app.view.controls.ctltwave.GetSelection.side_effect = [1, -1]
        app.on_flip_twave("menu")
        self.assertEqual(self.config.gasmass, self.im.IM_TWAVE_GAS_MASS)
        app.on_flip_twave("menu")
        self.assertEqual(self.config.twaveflag, -1)
        self.assertEqual(self.config.gasmass, self.im.IM_TWAVE_GAS_MASS)
        self.assertEqual(app.view.controls.update_calibration_fields.call_count, 3)
