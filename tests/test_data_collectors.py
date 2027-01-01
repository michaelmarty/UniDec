"""Exercise the collector windows with real controls and small on-disk datasets."""

from importlib.util import find_spec
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import h5py
import numpy as np

from tests._test_support import assert_figure_exports, has_gui_display


def setUpModule():
    if not find_spec("wx") or not has_gui_display():
        raise unittest.SkipTest("wxPython requires a graphical display")
    import wx

    if wx.GetApp() is None:
        app = wx.App(False)
        unittest.addModuleCleanup(app.Destroy)


class CollectorTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx
        from unidec import DataCollector
        from unidec.metaunidec import ultrameta

        cls.wx = wx
        cls.spectra = DataCollector
        cls.meta = ultrameta
        cls.app = wx.GetApp()

    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.folder = Path(temp.name)

    def frame(self, module, **kwargs):
        window = module.DataCollector(None, "Collector", directory=str(self.folder), **kwargs)
        self.addCleanup(self.destroy, window)
        return window

    def destroy(self, window):
        window.Destroy()
        self.app.Yield()

    def file_dialog(self, path=None, paths=()):
        accepted = path is not None or bool(paths)
        return Mock(
            ShowModal=Mock(return_value=self.wx.ID_OK if accepted else self.wx.ID_CANCEL),
            GetPath=Mock(return_value=str(path)),
            GetPaths=Mock(return_value=[str(p) for p in paths]),
        )


class TestDataCollector(CollectorTests):
    def test_blank_fitting_window_reports_message_without_starting(self):
        frame = self.frame(self.spectra)
        frame.ypanel.list.add_line("peak.txt", var1=1)
        frame.xpanel.list.populate([["200", 1, 0]])
        frame.data = [np.array([[199., 0], [200., 1], [201., 0]])]
        frame.ctlwindow.SetValue("")
        with patch.object(self.spectra, "MD_Fitter") as fit, \
                patch.object(frame.plot4, "clear_plot") as clear, \
                patch("builtins.print") as output:
            frame.on_fitting()
        fit.assert_not_called()
        clear.assert_not_called()
        self.assertTrue(any("Window" in str(c) and "enter" in str(c).lower()
                            for c in output.call_args_list))

    def test_real_binding_fit_recovers_kd_from_extracted_peak_fractions(self):
        frame = self.frame(self.spectra)
        frame.ctldata.SetSelection(0)
        frame.ctlnorm.SetValue(False)
        frame.ctlnorm2.SetValue(False)
        frame.ctlbootstrap.SetValue("0")
        frame.ctlmaxsites.SetValue("1")
        frame.xpanel.list.populate([["100", 1, 0], ["200", 1, 1]])
        # P_total=1, Kd=2: L_total = L_free + [PL], [PL]=L_free/(2+L_free).
        for index, (ligand, bound) in enumerate(((0, 0), (0.7, 0.2),
                                                (4 / 3, 1 / 3), (2.5, 0.5), (14 / 3, 2 / 3))):
            path = self.folder / f"binding{index}.txt"
            np.savetxt(path, [[0, 0], [100, 1 - bound], [200, bound], [300, 0]])
            frame.ypanel.list.add_line(str(path), var1=ligand, var2=1)
        frame.on_run()
        frame.on_kd_fit(None)
        np.testing.assert_allclose(np.loadtxt(self.folder / "fits_kds.txt"), 2, atol=1e-5)
        self.assertFalse((self.folder / "fits_boots.txt").exists())

    def test_real_mass_fits_recover_relative_peak_areas(self):
        frame = self.frame(self.spectra)
        frame.ctldata.SetSelection(0)
        frame.ctlnorm2.SetValue(True)
        frame.ctlwindow.SetValue("0.04")
        frame.xpanel.list.populate([["0.3", 1, 0], ["0.7", 1, 1]])
        x = np.linspace(0, 1, 101)
        intensity = (2 * np.exp(-4 * np.log(2) * ((x - .3) / .04) ** 2)
                     + 6 * np.exp(-4 * np.log(2) * ((x - .7) / .04) ** 2))
        path = self.folder / "two_peaks.txt"
        np.savetxt(path, np.column_stack((x, intensity)))
        frame.ypanel.list.add_line(str(path), var1=1, var2=1)
        frame.on_run()
        frame.on_fitting()
        np.testing.assert_allclose(frame.extract, [[.25, .75]], atol=1e-4)
        np.testing.assert_allclose(np.loadtxt(self.folder / "extracts_fitted.txt"), [.25, .75], atol=1e-4)

    def test_empty_peaks_and_fallback_colormap(self):
        with patch.object(self.spectra, "colormaps", return_value=["jet"]):
            standalone = self.frame(self.spectra)
        self.assertEqual(standalone.config.cmap, "jet")
        config = self.spectra.unidecstructure.UniDecConfig()
        config.initialize()
        window = self.frame(self.spectra, config=config, pks=SimpleNamespace(peaks=[]))
        self.assertIs(window.config, config)
        self.assertEqual(window.xpanel.list.get_list(), [])
        window.make_grid_plots(None)
        window.on_fitting()
        self.assertFalse((self.folder / "extracts_fitted.txt").exists())
        with patch.object(window, "SetStatusText", side_effect=RuntimeError("status bar closed")) as status:
            window.on_motion(1, 2)
        status.assert_called_once_with("x=1.0000 y=2.00", number=1)

    def text_spectra(self, window):
        window.ctldata.SetSelection(0)
        for index, amplitudes in enumerate(([2, 4, 6], [3, 6, 9])):
            path = self.folder / f"spectrum{index}.txt"
            np.savetxt(path, np.column_stack(([0, 100, 200, 300, 400], [0, *amplitudes, 0])))
            window.ypanel.list.add_line(str(path), var1=index + 1, var2=10 + index)
        window.xpanel.list.populate([["100", 1, 0], ["200;300", 1, 1]])

    def hdf_spectra(self):
        path = self.folder / "spectra.hdf5"
        with h5py.File(path, "w") as hdf:
            scans = hdf.create_group("ms_dataset")
            scans.create_group("metadata")
            for index, attrs in [(10, {}), (2, {"var1": 3}), (4, {"collision_voltage": 7})]:
                scan = scans.create_group(str(index))
                scan.attrs.update(attrs)
                for name, scale in [("raw_data", 1), ("processed_data", 2),
                                    ("mass_data", 3), ("mass_data_dd", 4)]:
                    scan[name] = [[0, 0], [100, scale], [200, 2 * scale], [300, 3 * scale]]
            hdf["peaks/peakdata"] = [[100, 1], [200, 2]]
        return path

    def test_hdf5_collection_reloads_into_a_fresh_window(self):
        frame = self.frame(self.spectra, hdf_file=str(self.hdf_spectra()))
        frame.ctlnorm.SetValue(False)
        frame.ctlnorm2.SetValue(False)
        target = self.folder / "collection.json"
        with patch.object(self.wx, "FileDialog", return_value=self.file_dialog(target)):
            frame.on_save(None)
        restored = self.frame(self.spectra)
        restored.load(target)
        np.testing.assert_array_equal(restored.extract, [[3, 6]] * 3)
        self.assertEqual(restored.hdf5_file, str(self.folder / "spectra.hdf5"))
        self.assertEqual(restored.topname, "ms_dataset")
        self.assertTrue((Path(restored.directory) / "extracts.txt").is_file())

    def test_clearing_window_clears_previous_value(self):
        frame = self.frame(self.spectra)
        self.text_spectra(frame)
        frame.ctlwindow.SetValue("7")
        frame.ctlmin.SetValue("100")
        frame.ctlmax.SetValue("200")
        frame.update_get(None)
        frame.ctlwindow.SetValue("")
        frame.update_get(None)
        self.assertEqual(frame.window, "")

    def test_loading_legacy_collection_without_range_clears_previous_crop(self):
        frame = self.frame(self.spectra)
        self.text_spectra(frame)
        frame.ctlmin.SetValue("100")
        frame.ctlmax.SetValue("200")
        frame.update_get(None)
        target = self.folder / "legacy.json"
        target.write_text(json.dumps({"selection": 0}))
        frame.load(target)
        self.assertEqual(frame.range, [])
        np.testing.assert_array_equal(frame.data[0][:, 0], [0, 100, 200, 300, 400])

    def test_hdf5_doubledec_cancel_leaves_no_open_handle(self):
        frame = self.frame(self.spectra, hdf_file=str(self.hdf_spectra()))
        opened = []
        real_file = h5py.File

        def track(*args, **kwargs):
            handle = real_file(*args, **kwargs)
            opened.append(handle)
            self.addCleanup(handle.close)
            return handle
        with patch.object(self.spectra.h5py, "File", side_effect=track), \
                patch.object(self.wx, "FileDialog", return_value=self.file_dialog()):
            frame.on_doubledec(None)
        self.assertTrue(all(not handle.id.valid for handle in opened))

    def test_missing_output_directory_is_created(self):
        frame = self.frame(self.spectra)
        self.text_spectra(frame)
        target = self.folder / "new" / "results"
        frame.dirinput.SetValue(str(target))
        frame.on_run()
        self.assertTrue((target / "extracts.txt").is_file())
        self.assertTrue((target / "sums.txt").is_file())

    def test_blank_and_cropped_spectra_keep_finite_zero_extracts(self):
        for cropped in (False, True):
            with self.subTest(cropped=cropped):
                frame = self.frame(self.spectra)
                path = self.folder / "blank.txt"
                np.savetxt(path, [[100, 0], [200, 0], [300, 0]])
                frame.ctldata.SetSelection(0)
                frame.ypanel.list.add_line(str(path), var1=1)
                frame.xpanel.list.populate([["200", 1, 0]])
                if cropped:
                    frame.ctlmin.SetValue("500")
                    frame.ctlmax.SetValue("600")
                with np.errstate(divide="raise", invalid="raise"):
                    frame.on_run()
                np.testing.assert_array_equal(frame.extract, [[0]])
                np.testing.assert_array_equal(np.loadtxt(self.folder / "extracts.txt"), 0)

    def test_blank_spectrum_fitting_keeps_finite_zero_extracts(self):
        frame = self.frame(self.spectra)
        frame.ypanel.list.add_line("blank.txt", var1=1)
        frame.xpanel.list.populate([["200", 1, 0]])
        frame.data = [np.array([[100., 0], [200, 0], [300, 0]])]
        frame.var1 = [1]
        frame.ctlwindow.SetValue("10")
        with np.errstate(divide="raise", invalid="raise"):
            frame.on_fitting()
        np.testing.assert_array_equal(frame.extract, [[0]])
        np.testing.assert_array_equal(np.loadtxt(self.folder / "extracts_fitted.txt"), 0)

    def test_legacy_text_collection_can_be_loaded_saved_and_reopened(self):
        spectrum = self.folder / "legacy.txt"
        np.savetxt(spectrum, [[0, 0], [100, 2], [200, 4], [300, 6], [400, 0]])
        legacy = self.folder / "old.json"
        legacy.write_text(json.dumps({"x": [["200", 1, 0]],
                                     "y": [[spectrum.name, 1, 0, "All"]],
                                     "dir": str(self.folder), "selection": 0,
                                     "normalize": False, "normalize2": False}))
        frame = self.frame(self.spectra)
        frame.load(legacy)
        np.testing.assert_array_equal(frame.extract, [[4]])
        saved = self.folder / "new" / "collection.json"
        with patch.object(self.wx, "FileDialog", return_value=self.file_dialog(saved)):
            frame.on_save(None)
        restored = self.frame(self.spectra)
        restored.load(saved)
        np.testing.assert_array_equal(restored.extract, [[4]])
        self.assertEqual(restored.filetype, 0)

    def test_legacy_hdf5_collection_uses_the_already_open_source(self):
        path = self.hdf_spectra()
        frame = self.frame(self.spectra, hdf_file=str(path))
        legacy = self.folder / "old-hdf5.json"
        legacy.write_text(json.dumps({"filetype": 1, "selection": 2,
                                     "x": [["100", 1, 0]], "y": [["2", 1, 0, "All"]],
                                     "normalize": False, "normalize2": False}))
        frame.load(legacy)
        np.testing.assert_array_equal(frame.extract, [[3]])
        self.assertEqual(frame.hdf5_file, str(path))
        self.assertEqual(frame.topname, "ms_dataset")

    def test_empty_text_spectrum_exports_zero_and_reports_no_data(self):
        from contextlib import redirect_stdout
        from io import StringIO
        import warnings

        frame = self.frame(self.spectra)
        path = self.folder / "empty.txt"
        path.write_text("")
        frame.ctlwindow.SetValue("10")
        frame.ctldata.SetSelection(0)
        frame.ypanel.list.add_line(str(path), var1=1)
        frame.xpanel.list.populate([["200", 1, 0]])
        output = StringIO()
        with warnings.catch_warnings(), redirect_stdout(output), np.errstate(divide="raise", invalid="raise"):
            warnings.simplefilter("ignore", UserWarning)
            frame.on_run()
            frame.on_fitting()
        self.assertIn("WARNING: No data in selected range:", output.getvalue())
        np.testing.assert_array_equal(frame.extract, [[0]])
        np.testing.assert_array_equal(np.loadtxt(self.folder / "extracts.txt"), 0)
        np.testing.assert_array_equal(np.loadtxt(self.folder / "extracts_fitted.txt"), 0)

    def test_all_eight_extraction_choices_by_value(self):
        frame = self.frame(self.spectra)
        path = self.folder / "asymmetric.txt"
        np.savetxt(path, [[80, 0], [90, 1], [100, 6], [110, 10], [120, 4], [130, 0]])
        frame.ctldata.SetSelection(0)
        frame.ctlnorm.SetValue(False)
        frame.ctlnorm2.SetValue(False)
        frame.ctlwindow.SetValue("25")
        frame.ypanel.list.add_line(str(path), var1=1)
        frame.xpanel.list.populate([["100", 1, 0]])
        # Areas are sums of trapezoids; centers are explicit weighted sums.
        for choice, expected in enumerate([6, 10, 190, 2270/21, 110, 1700/16, 2180/20]):
            with self.subTest(choice=choice):
                frame.ctlextract.SetSelection(choice)
                frame.on_run()
                self.assertAlmostEqual(frame.extract[0, 0], expected)
        axis = np.arange(60., 141.)
        np.savetxt(path, np.column_stack((axis, np.exp(-0.5 * ((axis - 100) / 2) ** 2))))
        frame.ctlextract.SetSelection(7)
        frame.on_run()
        self.assertAlmostEqual(frame.extract[0, 0], 2 * np.sqrt(2 * np.pi), delta=0.01)

    def test_peak_rows_and_context_menu(self):
        frame = self.frame(self.spectra, pks=SimpleNamespace(peaks=[SimpleNamespace(mass=250)]))
        peaks = frame.xpanel.list
        self.assertEqual(peaks.get_list(), [["250", 1, 0]])
        frame.on_add_x(None)
        self.assertEqual(frame.ctllig.GetValue(), "1")
        peaks.SetItem(1, 0, "")
        self.assertEqual(peaks.get_maxes(), [1, 0])
        self.assertEqual(peaks.clear_list(), [0, 0])
        self.assertEqual(peaks.populate([150, 250]), [0, 0])
        self.assertEqual([row[0] for row in peaks.get_list()], ["150", "250"])
        for panel, count in [(frame.xpanel, 2), (frame.ypanel, 4)]:
            with patch.object(panel, "PopupMenu", side_effect=lambda menu: self.assertEqual(menu.GetMenuItemCount(), count)):
                panel.on_right_click(None)
        with patch.object(frame.ypanel, "fill_down") as fill:
            frame.ypanel.on_popup_three(None)
            frame.ypanel.on_popup_four(None)
            self.assertEqual([args.args[0] for args in fill.call_args_list], [2, 3])
        with self.assertRaises(SystemExit):
            self.spectra.ListCtrlPanel(frame, "invalid")

    def test_colormap_menu_updates_frame_and_recolors_rows(self):
        frame = self.frame(self.spectra)
        frame.ypanel.list.add_line("one.txt")
        frame.ypanel.list.add_line("two.txt")
        selected = frame.config.cmaps.index("viridis")
        frame.menu_fcmaps(Mock(GetId=Mock(return_value=500 + selected)))
        frame.menu_xcmaps(Mock(GetId=Mock(return_value=1500 + selected)))
        frame.check_cmaps()
        frame.update_get(None)
        self.assertTrue(frame.scalemenu.IsChecked(500 + selected))
        self.assertTrue(frame.scalemenu2.IsChecked(1500 + selected))
        np.testing.assert_allclose(frame.yvals[0][4:], self.spectra.mpl.colormaps["viridis"](0)[:3])

    def test_dialogs_paths_and_collection_round_trip(self):
        frame = self.frame(self.spectra)
        path = self.folder / "one.txt"
        dialog = self.file_dialog(paths=[path])
        with patch.object(self.wx, "FileDialog", return_value=dialog):
            frame.on_add_y(None)
        self.assertEqual(frame.ypanel.list.get_list()[0][:4], [str(path), 0, 0, "All"])
        frame.on_local_path(None)
        self.assertEqual(frame.ypanel.list.get_list()[0][0], path.name)
        frame.on_absolute_path(None)
        self.assertEqual(frame.ypanel.list.get_list()[0][0], str(path))
        frame.on_add_x(None)
        frame.ctlmin.SetValue("100")
        frame.ctlmax.SetValue("300")
        frame.ctlwindow.SetValue("7")
        frame.ctlbootstrap.SetValue("2")
        frame.ctlmaxsites.SetValue("3")
        target = self.folder / "session.json"
        with patch.object(self.wx, "FileDialog", return_value=self.file_dialog(target)):
            frame.on_save(None)
            saved = json.loads(target.read_text())
            self.assertEqual(saved["range"], [100, 300])
            self.assertEqual(saved["window"], 7)
            with patch.object(frame, "on_run") as run:
                frame.on_load(None)
                run.assert_called_once_with(0)
        target.write_text("{}")
        with patch.object(frame, "on_run"):
            frame.load(target)
        self.assertEqual(frame.filetype, 0)
        self.assertEqual(frame.ctlmaxsites.GetValue(), "3")
        cancelled = self.file_dialog()
        with patch.object(self.wx, "FileDialog", return_value=cancelled):
            for callback in (frame.on_save, frame.on_load, frame.on_hdf5_open, frame.on_add_y, frame.on_msms_norm):
                callback(None)
        cancelled.GetPath.assert_not_called()
        frame.ctlmin.SetValue("100")
        frame.ctlmax.SetValue("")
        frame.ctlbootstrap.SetValue("")
        frame.update_get(None)
        self.assertEqual(frame.range, [])
        self.assertEqual(frame.bootstrap, 1)
        for dialog in (self.file_dialog(self.folder), cancelled):
            with patch.object(self.wx, "DirDialog", return_value=dialog):
                frame.on_choose_dir(None)
            dialog.Destroy.assert_called()

    def test_text_extraction_range_normalization_and_grid(self):
        frame = self.frame(self.spectra)
        self.text_spectra(frame)
        frame.ctlmin.SetValue("0")
        frame.ctlmax.SetValue("300")
        frame.ctlwindow.SetValue("10")
        frame.shade_plots(None)
        frame.on_run(vals=[2, 3])
        np.testing.assert_allclose(frame.extract, [[1 / 3, 2 / 3], [1 / 3, 2 / 3]])
        np.testing.assert_allclose(np.loadtxt(self.folder / "sums.txt"), [[0, 0], [100, 5/3], [200, 10/3], [300, 5]])
        np.testing.assert_allclose(np.loadtxt(self.folder / "extracts.txt"), frame.extract)
        with patch.object(frame, "make_shade_plot", wraps=frame.make_shade_plot) as shade:
            frame.shade_plots(None)
        self.assertEqual([entry.args[:2] for entry in shade.call_args_list], [(100, 10), (200, 10), (300, 10)])
        frame.plot1.kdnorm = 1000
        frame.make_shade_plot(200, 20, "red")
        self.assertAlmostEqual(frame.plot1.subplot1.patches[-1].get_width(), .04)
        frame.on_motion(10, 20)
        self.assertEqual(frame.GetStatusBar().GetStatusText(1), "x=10.0000 y=20.00")
        frame.on_motion(None, None)

    def test_hdf5_import_and_extraction_modes(self):
        path = self.hdf_spectra()
        frame = self.frame(self.spectra, hdf_file=str(path))
        self.assertEqual(frame.indexes, [2, 4, 10])
        self.assertEqual([row[1] for row in frame.ypanel.list.get_list()], [3, 7, 10])
        self.assertEqual(frame.xpanel.list.get_maxes(), [1, 1])
        Path(frame.directory).mkdir()
        frame.ctlnorm.SetValue(False)
        frame.ctlnorm2.SetValue(False)
        for choice, scale in [(0, 1), (1, 2), (2, 3), (4, 4)]:
            with self.subTest(choice=choice):
                frame.ctldata.SetSelection(choice)
                frame.on_run()
                np.testing.assert_array_equal(frame.extract, [[scale, 2 * scale]] * 3)
        frame.ctldata.SetSelection(3)
        with patch("builtins.print") as output:
            frame.on_run()
        output.assert_called_once_with("ERROR: HDF5 Files not supported with IMMS data")
        with patch.object(self.wx, "FileDialog", return_value=self.file_dialog(path)), patch.object(frame, "open_hdf5") as open_hdf:
            frame.on_hdf5_open(None)
        open_hdf.assert_called_once_with(str(path))

    def test_text_run_output_formats_and_charge_selection(self):
        frame = self.frame(self.spectra)
        source = self.folder / "source.txt"
        outputs = self.folder / "source_unidecfiles"
        outputs.mkdir()
        spectrum = [[0, 0], [100, 9], [200, 0]]
        for name in ("input.dat", "mass.txt", "ccs.txt", "massdd.txt"):
            np.savetxt(outputs / name, spectrum)
        (outputs / "conf.dat").write_text("startz 1\nendz 2\n")
        np.array([[0, 0], [3, 6], [0, 0]], dtype=frame.config.dtype).tofile(outputs / "massgrid.bin")
        frame.xpanel.list.populate([[100, 2, 0]])
        frame.ypanel.list.add_line(source.name, var1=1, var2=5)
        frame.ctlnorm.SetValue(False)
        frame.ctlnorm2.SetValue(False)
        for choice, label in [(1, "m/z (Th)"), (2, "Mass (Da)"), (3, "CCS (A^2)"), (4, "Mass (Da)")]:
            with self.subTest(choice=choice):
                frame.ctldata.SetSelection(choice)
                frame.on_run()
                self.assertEqual(frame.xlabel, label)
                self.assertEqual(frame.var1, [5])
                np.testing.assert_array_equal(frame.extract, [[9]])
        frame.ctldata.SetSelection(2)
        for charge, expected in [("2", 6), ("N100:-100", 9), ("N-100:100", 9), ("0", 9), ("invalid", 9)]:
            with self.subTest(charge=charge):
                frame.ypanel.list.SetItem(0, 3, charge)
                frame.on_run()
                np.testing.assert_array_equal(frame.extract, [[expected]])
        self.assertEqual(frame.ypanel.list.get_list()[0][3], "All")

    def test_fitting_animation_and_secondary_windows_receive_extracted_data(self):
        frame = self.frame(self.spectra)
        frame.ctlwindow.SetValue("10")
        self.text_spectra(frame)
        frame.xpanel.list.SetItem(1, 0, "200")
        frame.on_run()
        with patch.object(self.spectra.UniFit, "KDmodel", return_value=SimpleNamespace(randfit=[[7, 8]])) as kd:
            frame.ctlbootstrap.SetValue("1")
            frame.on_kd_fit(None)
        self.assertEqual(kd.call_args.kwargs["maxsites"], 0)
        np.testing.assert_array_equal(np.loadtxt(self.folder / "fits_boots.txt"), [7, 8])
        with patch.object(self.spectra, "MD_Fitter",
                          side_effect=lambda data, **kw: (np.array([[0, 0, 2], [0, 0, 6]]), data[:, 1].copy())):
            frame.on_fitting()
        np.testing.assert_array_equal(frame.extract, [[.25, .75]] * 2)
        with patch.object(self.spectra.PlotAnimations, "AnimationWindow") as animate:
            for choice, mode in [(0, "mz"), (2, "Mass"), (3, "CCS")]:
                frame.datachoice = choice
                frame.on_animate(None)
                self.assertEqual(animate.call_args.kwargs["pksmode"], mode)
        with patch.object(self.spectra.Extract2D, "Extract2DPlot", return_value=SimpleNamespace(params=[1, 2])) as grid:
            frame.on_2dgrid(None)
        self.assertIs(grid.call_args.args[1], frame.grid)
        self.assertEqual(frame.gridparams, [1, 2])
        with patch.object(self.spectra.MassDefects, "MassDefectWindow") as defects:
            frame.on_defect(None)
        defects.assert_called_once()
        with patch.object(self.spectra, "AutocorrWindow") as autocorr:
            frame.on_autocorr(None)
        np.testing.assert_allclose(autocorr.return_value.initalize_dialog.call_args.args[1][:, 1],
                                   np.sum(frame.grid[:, :, 1], axis=0))
        with patch.object(self.spectra.miscwindows, "SingleInputDialog", return_value=Mock(value="Time")):
            frame.on_ylabel(None)
        self.assertEqual(frame.ylabel, "Time")

    def test_msms_normalization_uses_point_and_integrated_values(self):
        frame = self.frame(self.spectra)
        path = self.folder / "ms1.txt"
        np.savetxt(path, [[1, 1], [2, 2], [3, 9], [4, 4]])
        frame.yvals = [["one", 2, 0], ["two", 3, 2]]
        dialog = self.file_dialog(path)
        dialog.GetFilename.return_value = path.name
        dialog.GetDirectory.return_value = str(self.folder)
        with patch.object(self.wx, "FileDialog", return_value=dialog), patch.object(frame, "on_run") as run:
            frame.on_msms_norm(None)
        np.testing.assert_allclose(run.call_args.kwargs["vals"], [2 / 12, 1])

    def test_2d_animation_reads_grid_and_charge_metadata(self):
        frame = self.frame(self.spectra)
        outputs = self.folder / "source_unidecfiles"
        outputs.mkdir()
        source = self.folder / "source.txt"
        frame.ypanel.list.add_line(source.name, var1=1)
        self.assertEqual(frame.localpath, 0)
        axis = [[100, 1], [200, 2], [300, 3], [400, 4]]
        grid = np.array([[1, 2], [3, 4], [5, 6], [7, 8]], dtype=frame.config.dtype)
        for filename in ("input.dat", "mass.txt", "ccs.txt"):
            np.savetxt(outputs / filename, axis)
        for filename in ("grid.bin", "massgrid.bin", "massccs.bin"):
            grid.tofile(outputs / filename)
        for choice, metadata, compression, mode in [
            (1, "startz 3\nendz 4\n", "0", "mz"),
            (2, "startz 3\nnumz 2\n", "2", "Mass"),
            (3, "startz 3\nendz 4\n", "invalid", "CCS"),
        ]:
            with self.subTest(choice=choice):
                (outputs / "conf.dat").write_text(metadata)
                frame.ctldata.SetSelection(choice)
                with patch.object(self.spectra.miscwindows, "SingleInputDialog", return_value=Mock(value=compression)):
                    with patch.object(self.spectra.PlotAnimations, "AnimationWindow") as animate:
                        frame.on_animate2(None)
                self.assertEqual(animate.call_args.kwargs["pksmode"], mode)
                self.assertEqual(animate.call_args.kwargs["mode"], "2D")
                if compression != "2":
                    data = animate.call_args.args[1][0]
                    np.testing.assert_allclose(data[:, 1], [3, 4] * 4)
                    np.testing.assert_allclose(data[:, 2], grid.ravel() / 8)
        (outputs / "conf.dat").write_text("startz 3\n")
        with patch.object(self.spectra.miscwindows, "SingleInputDialog", return_value=Mock(value=0)):
            with patch.object(self.spectra.PlotAnimations, "AnimationWindow") as animate:
                frame.on_animate2(None)
            animate.assert_not_called()
        frame.ctldata.SetSelection(4)
        with patch.object(self.spectra.miscwindows, "SingleInputDialog") as dialog:
            frame.on_animate2(None)
        dialog.assert_not_called()

    def test_double_deconvolution_routes_managed_mass_file(self):
        frame = self.frame(self.spectra)
        outputs = self.folder / "source_unidecfiles"
        outputs.mkdir()
        mass_file = outputs / "mass.txt"
        kernel = self.folder / "kernel.txt"
        np.savetxt(mass_file, [[100, 1], [200, 2]])
        frame.ypanel.list.add_line("source.txt")
        with patch.object(self.wx, "FileDialog", return_value=self.file_dialog(kernel)):
            with patch.object(self.spectra.DoubleDec, "batch_dd") as batch:
                frame.on_doubledec(None)
        batch.assert_called_once_with([str(mass_file)], str(kernel))

    def test_double_deconvolution_hdf5_writes_dataset_and_closes_file(self):
        path = self.hdf_spectra()
        frame = self.frame(self.spectra, hdf_file=str(path))
        kernel = self.folder / "kernel.txt"
        np.savetxt(kernel, [[0, 1], [100, 1], [200, 1], [300, 1]])
        with h5py.File(path, "r+") as hdf:
            for index in (2, 4, 10):
                hdf[f"ms_dataset/{index}/mass_data"][:, 1] = 3
        # Constant signal and kernel give a constant normalized result.
        handle = h5py.File(path, "r+")
        self.addCleanup(handle.close)
        with patch.object(self.wx, "FileDialog", return_value=self.file_dialog(kernel)), \
                patch.object(self.spectra.h5py, "File", return_value=handle):
            frame.on_doubledec(None)
        self.assertFalse(handle.id.valid)
        with h5py.File(path, "r+") as hdf:
            for index in (2, 4, 10):
                np.testing.assert_array_equal(hdf[f"ms_dataset/{index}/mass_data"][:, 1], [3, 3, 3, 3])
                np.testing.assert_allclose(hdf[f"ms_dataset/{index}/mass_data_dd"][:],
                                           [[0, 1], [100, 1], [200, 1], [300, 1]])
        frame.ctldata.SetSelection(4)
        frame.ctlnorm.SetValue(False)
        frame.ctlnorm2.SetValue(False)
        frame.on_run()
        np.testing.assert_allclose(frame.extract, [[1, 1]] * 3)
        with patch.object(self.wx, "FileDialog", return_value=self.file_dialog()), \
                patch.object(self.spectra.h5py, "File") as opened:
            frame.on_doubledec(None)
        opened.assert_not_called()

    def test_hdf5_doubledec_failure_closes_file_and_preserves_previous_result(self):
        path = self.hdf_spectra()
        frame = self.frame(self.spectra, hdf_file=str(path))
        handle = h5py.File(path, "r+")
        self.addCleanup(handle.close)
        with patch.object(self.wx, "FileDialog", return_value=self.file_dialog(self.folder / "bad.txt")), \
                patch.object(self.spectra.h5py, "File", return_value=handle), \
                patch.object(self.spectra.DoubleDec, "import_kernel_and_run", side_effect=ValueError("bad kernel")), \
                self.assertRaisesRegex(ValueError, "bad kernel"):
            frame.on_doubledec(None)
        self.assertFalse(handle.id.valid)
        with h5py.File(path) as hdf:
            np.testing.assert_array_equal(hdf["ms_dataset/2/mass_data_dd"][:],
                                          [[0, 0], [100, 4], [200, 8], [300, 12]])

    def test_rejected_mass_charge_preserves_other_spectrum_data(self):
        frame = self.frame(self.spectra, hdf_file=str(self.hdf_spectra()))
        Path(frame.directory).mkdir()
        frame.ctldata.SetSelection(2)
        frame.ypanel.list.SetItem(0, 3, "invalid")
        populate = frame.ypanel.list.populate

        def reject_first_colored_update(rows, colors=None):
            if colors is not None and recolor.call_count == 1:
                raise ValueError("invalid row color")
            return populate(rows, colors=colors)

        with patch.object(frame.ypanel.list, "populate", side_effect=reject_first_colored_update) as recolor:
            frame.on_run()
        self.assertEqual(frame.ypanel.list.GetItemText(0, 3), "All")
        self.assertEqual(len(frame.data), 3)
        frame.window = None
        frame.ctlwindow.SetValue("")
        with patch.object(frame, "make_shade_plot") as shade:
            frame.shade_plots(None)
        self.assertEqual([call.args[:2] for call in shade.call_args_list], [(100, 0), (200, 0)])

    def test_unselected_data_type_leaves_previous_extraction(self):
        frame = self.frame(self.spectra)
        frame.data = [np.array([[100, 5]])]
        with patch.object(frame.ctldata, "GetSelection", return_value=self.wx.NOT_FOUND), patch("builtins.print") as output:
            frame.on_run()
        np.testing.assert_array_equal(frame.data, [[[100, 5]]])
        output.assert_called_once_with("ERROR: Select a data type before running extraction")

    def test_empty_grid_and_plot_errors_are_reported(self):
        frame = self.frame(self.spectra)
        with patch("builtins.print") as output:
            frame.on_export(None)
        output.assert_called_once_with("Grid is empty")
        frame.grid = [[[0, 0], [100, 1]], [[0, 0], [100, 2]]]
        frame.var1 = [1]
        with patch.object(frame.plot4, "plotrefreshtop", side_effect=ValueError), patch("builtins.print") as output:
            frame.make_grid_plots(None)
        self.assertEqual([call.args[0] for call in output.call_args_list], ["Failed total plot", "Failed to make 2D plot"])
        self.assertFalse(frame.plot4.flag)
        self.assertFalse(frame.plot2d.flag)
        with patch("builtins.print") as output:
            frame.on_export(None)
        output.assert_called_once_with("Failed to export data")

    def test_no_requested_peaks_still_builds_spectrum_grid(self):
        frame = self.frame(self.spectra)
        self.text_spectra(frame)
        frame.xpanel.list.clear_list()
        frame.on_run()
        self.assertEqual(frame.extract.shape, (2, 0))
        self.assertFalse((self.folder / "extracts.txt").exists())
        self.assertTrue((self.folder / "sums.txt").is_file())

    def test_2d_animation_filters_range_without_normalizing(self):
        frame = self.frame(self.spectra)
        outputs = self.folder / "source_unidecfiles"
        outputs.mkdir()
        source = self.folder / "source.txt"
        frame.ypanel.list.add_line(str(source))
        frame.ctldata.SetSelection(2)
        frame.ctlnorm.SetValue(False)
        frame.ctlmin.SetValue("200")
        frame.ctlmax.SetValue("250")
        np.savetxt(outputs / "mass.txt", [[100, 0], [200, 6], [300, 0]])
        np.array([[0, 0], [2, 4], [0, 0]], dtype=frame.config.dtype).tofile(outputs / "massgrid.bin")
        (outputs / "conf.dat").write_text("comment\n\nstartz 3\nendz 4\n")
        with patch.object(self.spectra.miscwindows, "SingleInputDialog", return_value=Mock(value="1")):
            with patch.object(self.spectra.PlotAnimations, "AnimationWindow") as animate:
                frame.on_animate2(None)
        np.testing.assert_array_equal(animate.call_args.args[1], [[[200, 3, 2], [200, 4, 4]]])

    def test_fit_without_bootstrap_export_and_optional_normalization(self):
        frame = self.frame(self.spectra)
        frame.ctlwindow.SetValue("10")
        self.text_spectra(frame)
        frame.xpanel.list.SetItem(1, 0, "200")
        frame.ctlnorm2.SetValue(False)
        frame.ctlmaxsites.SetValue("4")
        frame.on_run()
        with patch.object(self.spectra.UniFit, "KDmodel") as kd:
            frame.on_kd_fit(None)
        self.assertEqual(kd.call_args.kwargs["maxsites"], 4)
        self.assertFalse((self.folder / "fits_boots.txt").exists())
        frame.ctlbootstrap.SetValue("1")
        with patch.object(self.spectra.UniFit, "KDmodel", return_value=SimpleNamespace(randfit=None)):
            frame.on_kd_fit(None)
        self.assertTrue(frame.plot2.flag)
        with patch.object(self.spectra, "MD_Fitter",
                          side_effect=lambda data, **kw: (np.array([[0, 0, 2], [0, 0, 6]]), data[:, 1].copy())):
            frame.on_fitting()
        np.testing.assert_array_equal(frame.extract, [[2, 6]] * 2)

    def test_position_extraction_uses_spectrum_axis_label(self):
        frame = self.frame(self.spectra)
        self.text_spectra(frame)
        frame.xpanel.list.SetItem(1, 0, "200")
        frame.ctlextract.SetSelection(4)
        frame.ctlwindow.SetValue("7")
        frame.ctlnorm2.SetValue(False)
        frame.on_run()
        self.assertEqual(frame.plot2.subplot1.get_ylabel(), "m/z (Th)")

    def test_plot_updates_continue_when_individual_plot_operations_fail(self):
        frame = self.frame(self.spectra)
        self.text_spectra(frame)
        with patch.object(self.spectra.ud, "mergedata", side_effect=ValueError("incompatible axis")):
            frame.on_run()
        self.assertEqual(len(frame.grid), 1)
        self.assertEqual(frame.extract.shape, (2, 2))
        with patch.object(self.spectra.miscwindows, "SingleInputDialog", return_value=Mock(value="Time")):
            with patch.object(frame, "make_grid_plots", side_effect=ValueError("invalid grid")):
                with patch.object(frame, "makeplot2", side_effect=ValueError("invalid extracts")) as extract:
                    frame.on_ylabel(None)
                extract.assert_called_once_with()

    def test_plot_export_handlers_only_save_populated_figures(self):
        frame = self.frame(self.spectra)
        self.text_spectra(frame)
        frame.on_run()
        plots = ("plot1", "plot2", "plot3", "plot2d", "plot4")
        for name in plots:
            plot = getattr(frame, name)
            for flag in (False, True):
                with self.subTest(plot=name, flag=flag), patch.object(plot, "on_save_fig") as save:
                    plot.flag = flag
                    with patch.multiple(frame, **{other: Mock(flag=False) for other in plots if other != name}):
                        frame.on_save_fig(None)
                        frame.on_save_figPDF(None)
                    if flag:
                        stems = dict(plot1="Figure1", plot2="Figure2", plot3="Figure3",
                                     plot2d="Figure1_2D", plot4="Figure4")
                        assert_figure_exports(self, frame.directory, (stems[name],), save=save)
                    else:
                        save.assert_not_called()


class TestUltraMeta(CollectorTests):
    def test_fallback_colormap_and_explicit_config(self):
        with patch.object(self.meta, "colormaps", return_value=["jet"]):
            standalone = self.frame(self.meta)
        self.assertEqual(standalone.config.cmap, "jet")
        config = self.meta.unidecstructure.UniDecConfig()
        config.initialize()
        frame = self.frame(self.meta, config=config)
        self.assertIs(frame.config, config)
        self.assertEqual(frame.xpanel.list.get_list(), [])

    def project(self, name="sample", axis=(10, 20, 30), intensities=(0, 2, 4), charge=(2, 3, 4),
                config=None, attrs=None):
        path = self.folder / f"{name}.hdf5"
        with h5py.File(path, "w") as hdf:
            group = hdf.create_group("config")
            group.attrs.update(dict(exnorm=0, exchoice=0, exwindow=5) if config is None else config)
            scans = hdf.create_group("ms_dataset")
            scans.attrs["num"] = len(axis)
            scans["mass_axis"] = [100, 205, 310]
            scans["mass_sum"] = [1, 2, 3]
            scans["mass_grid"] = [[1, 2, 3]] * len(axis)
            for i, value in enumerate(axis):
                scan = scans.create_group(str(i))
                scan.attrs.update({"var1": value} if attrs is None else attrs[i])
                scan["charge_data"] = [[1., 0.], [2., 1.]]
            hdf["peaks/peakdata"] = [[100, 1], [200, 2]]
            hdf["peaks/ultrapeakdata"] = [100]
            hdf["peaks/ultraextracts"] = np.array(intensities)[:, None]
            if charge is not None:
                hdf["peaks/ultrazextracts"] = np.array(charge)[:, None]
        return path

    def select(self, window, paths, labels=None):
        if labels is None:
            labels = ["series"] * len(paths)
        window.ypanel.list.populate([[str(p), "red", "-", label] for p, label in zip(paths, labels)])
        window.xpanel.list.populate([[self.meta.mdkeys[0], "100", "100", "From File"]])

    def test_grouped_extractions_remove_zeros_and_export_lab_frame(self):
        frame = self.frame(self.meta)
        first = self.project()
        second = self.project("replicate", intensities=(0, 4, 8))
        self.select(frame, [first, second])
        frame.ctlzeros.SetValue(True)
        with patch.object(self.meta.mudeng, "metaunidec_call", return_value=0) as native:
            frame.on_lab_frame()
        self.assertEqual([call.kwargs["path"] for call in native.call_args_list], [str(first), str(second)])
        self.assertEqual(frame.ylabel, "Collision Energy (eV)")
        with h5py.File(self.folder / "Extracts.hdf5") as hdf:
            np.testing.assert_allclose(hdf["series 100/ultraextracts"], [[60, 120], [3, 6], [1, 2], [3, 4], [0, 0]])

        first = self.project("first", axis=(1,), intensities=(3,), charge=(2,))
        second = self.project("second", axis=(2,), intensities=(4,), charge=(3,))
        empty = self.project("empty", axis=(), intensities=(), charge=())
        repeated = self.project("repeated", axis=(5, 5), intensities=(6, 7), charge=(4, 4))
        self.select(frame, [first, second, empty, repeated], ["unmatched", "unmatched", "empty", "repeated"])
        with patch.object(frame, "update_hdf5"), patch("builtins.print") as output:
            frame.on_run()
        self.assertEqual(frame.data, [])
        reports = [call.args[0] for call in output.call_args_list if call.args]
        self.assertEqual(reports.count("Not enough x values to group, skipping"), 2)
        self.select(frame, [first, second, empty], ["one", "two", "empty"])
        with patch.object(self.meta.mudeng, "metaunidec_call", return_value=0):
            frame.on_run()
            frame.on_plot_all()
        self.assertEqual([row[0] for row in frame.data], [["one 100"], ["two 100"]])
        self.assertTrue(any(isinstance(child, self.meta.BarGraphWindow) for child in frame.GetChildren()))

    def test_legacy_config_and_charge_fallback(self):
        frame = self.frame(self.meta)
        path = self.project(charge=None, config=dict(exnorm=0, exchoice=6, exwindow=8))
        self.select(frame, [path.name])
        frame.localpath = 1
        frame.load_x_from_peaks()
        self.assertEqual(frame.xpanel.list.get_list()[0][1], "100")
        self.assertEqual((frame.config.exchoice, frame.config.exchoicez, frame.config.exthresh), (0, 1, 10))
        with patch.object(self.meta.mudeng, "metaunidec_call", return_value=3):
            frame.on_run()
        self.assertIn(str(path), frame.GetStatusBar().GetStatusText(2))
        np.testing.assert_array_equal(frame.data[0][4], [2, 2, 2])
        with h5py.File(path) as hdf:
            self.assertEqual(hdf["config"].attrs["exwindow"], 8)
            self.assertEqual(self.meta.read_attr(-1, "unknown", hdf["config"]), -1)
            self.assertEqual(self.meta.read_attr(-1, "exwindow", hdf["config"]), 8)

    def test_collection_round_trip_resolves_missing_saved_directory(self):
        frame = self.frame(self.meta)
        path = self.project()
        self.select(frame, [path])
        frame.ctlzeros.SetValue(True)
        settings = self.folder / "settings.json"
        with patch.object(self.wx, "FileDialog", return_value=self.file_dialog(settings)):
            frame.on_save(None)
            data = json.loads(settings.read_text())
            self.assertTrue(data["zeros"])
            data["dir"] = str(self.folder / "removed")
            settings.write_text(json.dumps(data))
            with patch.object(frame, "on_run") as run:
                frame.on_load(None)
            run.assert_called_once_with(0)
        self.assertEqual(frame.directory, str(self.folder))
        self.assertEqual(frame.ypanel.list.get_list()[0][0], str(path))

    def test_empty_collection_and_first_file_dialog(self):
        frame = self.frame(self.meta)
        frame.on_run()
        self.assertEqual(frame.data, [])
        frame.on_plot_all()
        frame.load_params_from_hdf5()
        path = self.project()
        frame.localpath = 1
        with patch.object(self.wx, "FileDialog", return_value=self.file_dialog(paths=[path])):
            frame.on_add_y(None)
        self.assertEqual(frame.localpath, 0)
        self.assertEqual(frame.xpanel.list.get_list()[0][1], "100")
        frame.on_add_x(None)
        self.assertEqual(frame.xpanel.list.get_list()[1][:2], [self.meta.mdkeys[1], "1"])
        with patch.object(self.wx, "FileDialog", return_value=self.file_dialog(paths=[self.project("next")])):
            with patch.object(frame, "load_x_from_peaks") as load_peaks:
                frame.on_add_y(None)
        load_peaks.assert_not_called()

    def test_empty_legacy_collection_keeps_current_settings(self):
        frame = self.frame(self.meta)
        path = self.project()
        self.select(frame, [path])
        settings = self.folder / "empty.json"
        settings.write_text("{}")
        frame.ctlzeros.SetValue(True)
        frame.update_get()
        with patch.object(frame, "on_run") as run:
            frame.load(settings)
        run.assert_called_once_with(0)
        self.assertEqual(frame.ypanel.list.get_list()[0][0], str(path))
        self.assertTrue(frame.ctlzeros.GetValue())
        self.assertEqual(frame.directory, str(self.folder))
        existing = self.folder / "existing"
        existing.mkdir()
        settings.write_text(json.dumps({"dir": str(existing)}))
        with patch.object(frame, "on_run"):
            frame.load(settings)
        self.assertEqual(frame.directory, str(existing))

    def test_missing_empty_and_absolute_peak_projects(self):
        frame = self.frame(self.meta)
        path = self.project()
        with h5py.File(path, "a") as hdf:
            del hdf["peaks/peakdata"]
            del hdf["peaks/ultrapeakdata"]
        self.select(frame, [path])
        with patch.object(self.meta.mudpres, "UniDecApp") as presenter:
            frame.open_file_in_meta()
        presenter.return_value.open_file.assert_called_once_with(str(path))
        frame.load_x_from_peaks()
        self.assertEqual(frame.xpanel.list.get_list(), [])
        frame.xpanel.list.add_line(val=100)
        self.select(frame, [self.folder / "missing.hdf5"])
        frame.load_x_from_peaks(index=-1)
        frame.load_x_from_peaks()
        self.assertEqual(frame.xpanel.list.get_list()[0][1], "100")

    def test_incomplete_peak_row_and_scan_metadata_fall_back(self):
        frame = self.frame(self.meta)
        path = self.project(axis=(10, 20, 30, 40, 50), intensities=(1, 2, 3, 4, 5),
                            charge=(2, 2, 2, 2, 2), attrs=[
                                {"Activation": 10}, {"Variable 1": 20}, {"collision_voltage": 30},
                                {"Collision Voltage": 40}, {},
                            ])
        with h5py.File(path, "a") as hdf:
            hdf["peaks/ultrapeakdata"][:] = [0]
        self.select(frame, [path])
        frame.v1name = "Activation"
        with patch.object(frame.xpanel.list, "get_list", return_value=[["?", "invalid"]]):
            with patch.object(frame, "update_hdf5"):
                frame.on_run()
        self.assertEqual(frame.ylabel, "Activation")
        self.assertEqual(frame.data[0][0], ["series 0"])
        np.testing.assert_array_equal(frame.data[0][1], [4, 10, 20, 30, 40])
        np.testing.assert_array_equal(frame.data[0][2], [5, 1, 2, 3, 4])
        with h5py.File(path, "a") as hdf:
            attrs = hdf["ms_dataset/0"].attrs
            del attrs["Activation"]
            attrs["Collision Voltage"] = 10
        frame.ylabel = ""
        with patch.object(frame.xpanel.list, "get_list", return_value=[["?", "invalid"]]):
            with patch.object(frame, "update_hdf5"):
                frame.on_run()
        self.assertEqual(frame.ylabel, "Collision Voltage")

    def test_relative_paths_are_based_on_selected_directory(self):
        frame = self.frame(self.meta)
        subdir = self.folder / "samples"
        subdir.mkdir()
        sample = subdir / "sample.hdf5"
        self.select(frame, [sample])
        frame.on_local_path(None)
        frame.on_local_path(None)
        self.assertEqual(frame.ypanel.list.get_list()[0][0], str(Path("samples") / sample.name))
        frame.on_absolute_path(None)
        self.assertEqual(frame.ypanel.list.get_list()[0][0], str(sample))

    def test_fit_modes_export_fit_parameters_and_build_bar_plots(self):
        frame = self.frame(self.meta)
        self.select(frame, [self.project(), self.project("another")], ["first", "second"])
        frame.ctlzeros.SetValue(True)
        for fit, method, size, dispatch in [
            ("exp", "exp_fit", 2, frame.on_exp_fit),
            ("lin", "lin_fit", 2, frame.on_lin_fit),
            ("sig", "sig_fit", 4, frame.on_sig_fit),
        ]:
            with self.subTest(fit=fit), patch.object(self.meta.ud, method,
                    side_effect=lambda x, y: (np.arange(1, size + 1), y.copy())) as fit_model:
                dispatch()
                self.assertEqual(fit_model.call_count, 6)
                window = next(w for w in frame.GetChildren() if isinstance(w, self.meta.BarGraphWindow))
                try:
                    self.assertEqual(len(window.plots), size)
                    self.assertEqual(window.plotname, fit.capitalize() + "_Fit")
                finally:
                    self.destroy(window)
                with h5py.File(self.folder / "Extracts.hdf5") as hdf:
                    for label in ("first 100", "second 100"):
                        np.testing.assert_array_equal(hdf[label + "/fits"], np.arange(1, size + 1))
                        np.testing.assert_array_equal(hdf[label + "/zfits"], np.arange(1, size + 1))

    def test_exponential_error_bars_use_amplitudes_at_the_first_observation(self):
        frame = self.frame(self.meta)
        observations = np.array([10., 20., 30., 40.])
        elapsed = observations - observations[0]
        first = self.project("fast", axis=observations, intensities=3 * np.exp(-0.2 * elapsed),
                             charge=4 * np.exp(-0.1 * elapsed))
        second = self.project("slow", axis=observations, intensities=5 * np.exp(-0.1 * elapsed),
                              charge=4 * np.exp(-0.1 * elapsed))
        self.select(frame, [first, second])
        with patch.object(frame, "on_bar_graphs") as bars:
            frame.on_exp_fit()
        fits, labels, errors = bars.call_args.args
        self.assertEqual(labels, ["series"])
        np.testing.assert_allclose(errors, [[0.05, 1.0]], rtol=1e-6)
        self.assertGreater(fits[0][1], 3.9)

    def test_plot_all_and_mass_defect_for_hdf5_grid(self):
        frame = self.frame(self.meta)
        self.select(frame, [self.project()])
        with patch.object(self.meta.mudeng, "metaunidec_call", return_value=0) as native:
            frame.on_plot_all()
            native.assert_called_once_with(frame.config, "-grids")
            window = next(w for w in frame.GetChildren() if isinstance(w, self.meta.BarGraphWindow))
            try:
                np.testing.assert_array_equal(window.plots[0][0].subplot1.lines[0].get_ydata(), [1, 2, 3])
            finally:
                self.destroy(window)
            with patch.object(self.meta.ud, "kendrick_analysis") as kendrick:
                frame.on_plot_all_MD()
            kendrick.assert_not_called()
            with h5py.File(frame.hdf5_file, "a") as hdf:
                hdf["config"].attrs["molig"] = 100
            with patch.object(self.meta.ud, "kendrick_analysis", wraps=self.meta.ud.kendrick_analysis) as kendrick:
                frame.on_plot_all_MD()
            self.assertEqual(kendrick.call_args.args[1], 100)

    def test_extracts_align_replicate_axes_and_support_explicit_peak_colors(self):
        frame = self.frame(self.meta)
        first = self.project("first", axis=(10, 20, 30))
        second = self.project("second", axis=(10, 20, 40), intensities=(4, 6, 8))
        self.select(frame, [first.name, second.name])  # names alone switch the window to local paths
        frame.xpanel.list.SetItem(0, 3, "blue")
        with patch.object(frame, "update_hdf5"), patch.object(frame.plot1, "errorbars", wraps=frame.plot1.errorbars) as bars:
            frame.on_run()
        self.assertEqual(frame.localpath, 1)
        np.testing.assert_allclose(frame.data[0][1], [10, 20])
        np.testing.assert_allclose(frame.data[0][2], [2, 4])
        self.assertEqual(bars.call_args.kwargs["color"], "blue")
        with h5py.File(self.folder / "Extracts.hdf5") as hdf:
            self.assertIn("series 100", hdf)

    def test_no_consensus_skips_series_without_discarding_other_groups(self):
        frame = self.frame(self.meta)
        self.select(frame, [
            self.project("first", axis=(10, 20, 30)),
            self.project("second", axis=(50, 60, 70)),
            self.project("third", axis=(60, 70, 80)),
        ], ["disjoint", "disjoint", "other"])
        with patch.object(frame, "update_hdf5"):
            frame.on_run()
        self.assertEqual([row[0] for row in frame.data], [["other 100"]])

    def test_no_peak_index_uses_zero_and_damaged_peak_metadata_is_reported(self):
        frame = self.frame(self.meta)
        path = self.project()
        self.select(frame, [path])
        frame.xpanel.list.clear_list()
        with patch.object(self.meta.mudeng, "metaunidec_call", return_value=0):
            frame.on_run()
        self.assertEqual(frame.data[0][0], ["series 0"])
        with h5py.File(path, "a") as hdf:
            del hdf["peaks/peakdata"]
        frame.load_x_from_peaks()
        self.assertEqual(frame.xpanel.list.get_list()[0][1], "0")
        with h5py.File(path, "a") as hdf:
            del hdf["peaks/ultrapeakdata"]
            hdf["peaks/peakdata"] = [100]
        with patch("builtins.print") as output:
            frame.load_x_from_peaks()
        self.assertEqual(output.call_args.args[0], "Unable to detect peaks")
        path.unlink()

    def test_read_only_extraction_destination_keeps_plotted_data(self):
        frame = self.frame(self.meta)
        self.select(frame, [self.project()])
        (self.folder / "Extracts.hdf5").mkdir()
        with patch.object(frame, "update_hdf5"), patch("builtins.print") as output:
            frame.on_run()
        self.assertTrue(any(isinstance(c.args[0], str) and c.args[0] == "Failed to Export Output:"
                            for c in output.call_args_list))
        np.testing.assert_array_equal(frame.data[0][2], [0, 2, 4])
        self.assertTrue(frame.plot1.flag)

    def test_figure_paths_axis_label_and_cancelled_dialogs(self):
        frame = self.frame(self.meta)
        self.select(frame, [self.project()])
        with patch.object(frame, "update_hdf5"):
            frame.on_run()
        with patch.object(frame.plot1, "on_save_fig") as first, patch.object(frame.plot2, "on_save_fig") as second:
            frame.on_save_fig(None)
            frame.on_save_figPDF(None)
            assert_figure_exports(self, frame.directory, ("Figure1",), save=first)
            assert_figure_exports(self, frame.directory, ("Figure2",), save=second)
            for plot in (frame.plot1, frame.plot2):
                plot.flag = False
            frame.on_save_fig(None)
            frame.on_save_figPDF(None)
        cancelled = self.file_dialog()
        with patch.object(self.wx, "FileDialog", return_value=cancelled):
            frame.on_save(None)
            frame.on_load(None)
            frame.on_add_y(None)
        cancelled.GetPath.assert_not_called()
        for dialog in (self.file_dialog(self.folder), cancelled):
            with patch.object(self.wx, "DirDialog", return_value=dialog):
                frame.on_choose_dir(None)
            dialog.Destroy.assert_called()
        with patch.object(self.meta.miscwindows, "SingleInputDialog", return_value=Mock(value="Activation")):
            with patch.object(frame, "on_run", side_effect=ValueError) as run:
                frame.on_ylabel(None)
        run.assert_called_once_with()
        self.assertEqual(frame.ylabel, "Activation")

    def test_error_updating_hdf5_does_not_dispatch_native_extraction(self):
        frame = self.frame(self.meta)
        path = self.project()
        self.select(frame, [path])
        frame.update_get()
        with patch.object(self.meta, "replace_dataset", side_effect=OSError("read only")):
            with patch.object(frame, "run_hdf5") as run:
                frame.update_hdf5(str(path))
        run.assert_not_called()
        self.assertIn(str(path), frame.GetStatusBar().GetStatusText(2))
        path.unlink()

    def test_plot_all_legacy_voltage_metadata_and_absolute_paths(self):
        frame = self.frame(self.meta)
        first = self.project("first", attrs=[{"collision_voltage": 12}, {"Collision Voltage": 15}, {}])
        second = self.project("second", attrs=[{"Collision Voltage": 4}, {"collision_voltage": 8}, {}])
        for path in (first, second):
            self.select(frame, [path.name])
            frame.localpath = 1
            frame.ylabel = ""
            with patch.object(self.meta.mudeng, "metaunidec_call", return_value=0) as native:
                frame.on_plot_all()
            native.assert_called_once_with(frame.config, "-grids")
            self.assertEqual(frame.hdf5_file, str(path))
            self.assertEqual(frame.ylabel, "Collision Voltage")
            window = next(w for w in frame.GetChildren() if isinstance(w, self.meta.BarGraphWindow))
            self.destroy(window)

    def test_exp_and_sig_for_two_groups_without_zero_filter(self):
        frame = self.frame(self.meta)
        self.select(frame, [self.project("one"), self.project("two")], ["first", "second"])
        for mode, dimensions in [("exp", 2), ("sig", 4)]:
            with self.subTest(mode=mode), patch.object(self.meta.ud, mode + "_fit",
                    side_effect=lambda x, y: (np.arange(1, dimensions + 1), y.copy())):
                frame.on_run(fit=mode)
                self.assertEqual([len(row[1]) for row in frame.data], [3, 3])
                window = next(w for w in frame.GetChildren() if isinstance(w, self.meta.BarGraphWindow))
                self.assertEqual(len(window.plots), dimensions)
                self.destroy(window)
        with patch("builtins.print") as output:
            frame.on_run(fit="unknown")
        messages = [call.args[0] for call in output.call_args_list if isinstance(call.args[0], str)]
        self.assertIn("ERROR: Unsupported fit type", messages)
        self.assertIn("Error: bad fit given", messages)

    def test_bar_graphs_supply_default_colors_and_parameter_order(self):
        frame = self.frame(self.meta)
        for plot, fit, expected in [
            ("on_exp_plot", [2, 7], ["Rate", "Amplitude"]),
            ("on_lin_plot", [2, 7], ["Slope", "Intercept"]),
            ("on_sig_plot", [2, 7, 11, 13], ["Midpoint", "Slope Parameter", "Amplitude", "Baseline"]),
        ]:
            with self.subTest(plot=plot):
                window = self.meta.BarGraphWindow(frame, "Fits", str(self.folder))
                try:
                    getattr(window, plot)([fit], ["series"], [[.1] * len(fit)])
                    self.assertEqual([p.subplot1.get_title() for p in window.plots], expected)
                    self.assertEqual([p.subplot1.patches[1].get_height() for p in window.plots], fit)
                finally:
                    self.destroy(window)

    def test_imports_legacy_peak_and_axis_metadata(self):
        frame = self.frame(self.meta)
        path = self.project(
            config=dict(exnorm=0, exnormz=1, exchoice=7, exchoicez=1, exwindow=8, exthresh=25),
            attrs=[{"collision_voltage": 12}, {"Collision Voltage": 15}, {"var1": "bad"}],
        )
        with h5py.File(path, "a") as hdf:
            hdf["ms_dataset"].attrs["v1name"] = "Activation"
            hdf["config"].attrs["molig"] = [12]
            self.assertEqual(self.meta.read_attr(0, "molig", hdf["config"]), 12)
            del hdf["peaks/ultrapeakdata"]
            del hdf["ms_dataset/2/charge_data"]
        self.select(frame, [path])
        frame.load_x_from_peaks()
        self.assertEqual([row[1] for row in frame.xpanel.list.get_list()], ["100", "200"])
        self.assertEqual((frame.config.exchoice, frame.config.exchoicez), (0, 0))
        self.assertEqual(frame.v1name, "Activation")
        frame.xpanel.list.SetItem(1, 0, "")
        with patch.object(self.meta.mudeng, "metaunidec_call", return_value=0):
            frame.on_run()
        np.testing.assert_array_equal(frame.data[0][1], [2, 12, 15])
        np.testing.assert_array_equal(frame.data[0][2], [4, 0, 2])

    def test_peak_selection_loads_settings_from_selected_file(self):
        frame = self.frame(self.meta)
        settings = dict(exnorm=0, exchoice=0, exwindow=20)
        self.select(frame, [self.project(), self.project("second", config=settings)])
        frame.load_x_from_peaks(index=1)
        self.assertEqual(frame.config.exwindow, 20)

    def test_meta_window_launch_retries_and_reports_failure(self):
        frame = self.frame(self.meta)
        path = self.project()
        self.select(frame, [path.name])
        frame.localpath = 1
        failed = Mock()
        failed.open_file.side_effect = RuntimeError("failed")
        recovered = Mock()
        with patch.object(self.meta.mudpres, "UniDecApp", side_effect=[failed, recovered]) as launcher:
            frame.open_file_in_meta()
            frame.open_file_in_meta()
        self.assertEqual(launcher.call_count, 2)
        self.assertEqual(recovered.open_file.call_count, 2)
        recovered.open_file.assert_called_with(str(path))
        with patch.object(self.meta.mudpres, "UniDecApp", return_value=failed), patch("builtins.print") as output:
            frame.mudwin = failed
            frame.open_file_in_meta()
        self.assertEqual(output.call_args.args[0], "ERROR: MetaUniDec:")
        with patch.object(self.meta.mudpres, "UniDecApp") as launcher:
            self.select(frame, ["missing.hdf5"])
            frame.open_file_in_meta()
            frame.open_file_in_meta(index=-1)
        launcher.assert_not_called()

    def test_missing_files_and_invalid_config(self):
        frame = self.frame(self.meta)
        path = self.folder / "missing.hdf5"
        self.select(frame, [path])
        frame.update_get()
        frame.ctlextractwindow.SetValue("invalid")
        frame.ctlextractthresh.SetValue("")
        frame.load_params_from_hdf5()
        self.assertEqual((frame.config.exwindow, frame.config.exthresh), (0, 0))
        frame.config.exchoice = 99
        frame.update_gui()
        self.assertEqual(frame.ctlextract.GetSelection(), 0)
        with patch.object(self.meta.mudeng, "metaunidec_call") as native:
            frame.run_hdf5(str(path))
            frame.on_run()
        native.assert_not_called()
        frame.on_motion2(3, 8)
        self.assertEqual(frame.GetStatusBar().GetStatusText(1), "x=3.0000 y=8.00")
        frame.on_motion2(None, 0)
        with patch.object(frame, "SetStatusText", side_effect=RuntimeError("status bar closed")) as status:
            frame.on_motion2(3, 8)
        status.assert_called_once_with("x=3.0000 y=8.00", number=1)

    def test_bar_plot_save_wrappers_and_unused_cells(self):
        frame = self.frame(self.meta)
        window = self.meta.BarGraphWindow(frame, "Fits", str(self.folder))
        self.addCleanup(self.destroy, window)
        window.setup_window_generic(1, 2)
        window.plots[0][0].flag = True
        with patch.object(window.plots[0][0], "on_save_fig") as first:
            with patch.object(window.plots[0][1], "on_save_fig") as second:
                flags, files = window.save_all_figures("svg", header="Series_")
                self.assertEqual(flags, [1])
                self.assertEqual(files, [[1, "Series_Plot_0.svg"]])
                window.on_save_figure_png(None, dpi=120)
                window.on_save_figure_pdf(None)
                second.assert_not_called()
        self.assertEqual([Path(c.args[1]).suffix for c in first.call_args_list], [".svg", ".png", ".pdf"])
        self.assertEqual(first.call_args_list[1].kwargs, {"dpi": 120})
