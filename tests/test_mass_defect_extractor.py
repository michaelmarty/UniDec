"""Exercise extraction, fits, and exports from the mass-defect grid."""

from contextlib import redirect_stdout
from importlib.util import find_spec
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import Mock, patch

import numpy as np

from tests._test_support import assert_figure_exports, has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestMassDefectExtractor(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from unidec.modules import MassDefectExtractor

        cls.module = MassDefectExtractor
        cls.wx = MassDefectExtractor.wx
        cls.app = cls.wx.GetApp()
        if cls.app is None:
            cls.app = cls.wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.directory = Path(temp.name)
        self.x = np.array([0., 0.25, 0.5, 0.75])
        self.y = np.array([5., 10.])
        self.data = np.array([[1., 3., 5., 2.], [2., 4., 7., 3.]])
        self.parent = self.wx.Frame(None)
        self.parent.directory = str(self.directory)
        self.addCleanup(self.app.Yield)
        self.addCleanup(self.parent.Destroy)
        self.config = self.module.unidecstructure.UniDecConfig()
        self.config.filename = "sample.txt"

    def window(self, **kwargs):
        kwargs.setdefault("config", self.config)
        return self.module.MassDefectExtractorWindow(self.parent, self.data, self.x, self.y, **kwargs)

    def test_extract_normalize_and_count_bound_ligands(self):
        frame = self.window()
        frame.on_extract()
        frame.on_fit()
        frame.on_total()
        frame.on_add_line(None)
        self.assertEqual(frame.grid, [])
        self.assertEqual(list(self.directory.iterdir()), [])

        frame.masslistbox.populate(self.x[:3])
        frame.ctlextract.SetSelection(0)
        frame.ctlnorm.SetSelection(2)
        frame.on_extract()
        expected = self.data[:, :3].T / self.data[:, :3].sum(axis=1)
        np.testing.assert_allclose(frame.grid, expected)
        np.testing.assert_allclose(np.loadtxt(self.directory / "sample_Mass_Defect_Extracts.txt"), expected)
        np.testing.assert_array_equal(np.loadtxt(self.directory / "sample_Mass_Defect_Extracts_xvals.txt"), self.y)
        self.assertEqual([tick.get_text() for tick in frame.plot2.subplot1.get_yticklabels()],
                         ["0.0", "0.25", "0.5"])

        frame.norm = 0
        frame.on_total()
        total = np.array([expected[0], expected[1] + 2 * expected[2]])
        np.testing.assert_allclose(frame.totgrid, total)
        np.testing.assert_allclose(np.loadtxt(self.directory / "sample_Mass_Defect_Extracts_Total.txt"), total)
        self.assertEqual([line.get_label() for line in frame.plot1.subplot1.get_lines()], ["Unbound", "Bound"])
        frame.on_add_line(None)
        for plot in (frame.plot5, frame.plot6):
            np.testing.assert_allclose([line.get_xdata() for line in plot.subplot1.lines[-3:]],
                                       [[x, x] for x in self.x[:3]])
        with patch.object(self.module.spreadsheet, "SpreadsheetFrame") as spreadsheet:
            frame.fill_grid()
        spreadsheet.assert_called_once_with(3, 3)

    def test_fit_passes_controls_and_overlays_each_fitted_spectrum(self):
        self.x -= 0.5
        self.config.peakcmap = "unknown"
        frame = self.window()
        frame.masslistbox.populate(self.x[1:3])
        frame.ctlmaxshift.SetValue("0.1")
        frame.ctlshiftguess.SetValue("-0.02")
        frame.ctlwidthguess.SetValue("0.03")
        frame.ctlnorm.SetSelection(0)
        fits = [np.array([[-0.25, 0.03, a], [0., 0.03, b]]) for a, b in ((3., 5.), (4., 7.))]
        curves = self.data * 0.75
        with patch.object(self.module.mf, "MD_Fitter", side_effect=list(zip(fits, curves))) as fitter:
            frame.on_fit()
        self.assertEqual(frame.centermode, 0)
        self.assertEqual(frame.colormap.name, "rainbow")
        for spectrum, call in zip(self.data, fitter.call_args_list):
            np.testing.assert_array_equal(call.args[0], np.column_stack((self.x, spectrum)))
            self.assertEqual(call.kwargs, dict(mds=[-0.25, 0.], maxshift=0.1, widthguess=0.03, shiftguess=-0.02))
        np.testing.assert_array_equal(frame.fits, fits)
        np.testing.assert_array_equal(frame.fitdats, curves)
        np.testing.assert_array_equal(frame.grid, [[3., 4.], [5., 7.]])
        dashed = [line for line in frame.plot5.subplot1.lines if line.get_linestyle() == "--"]
        self.assertEqual(len(dashed), 2)
        np.testing.assert_allclose(dashed[1].get_ydata(), curves[1] - frame.config.separation)

    def test_list_edits_and_oligomer_dialog_results(self):
        frame = self.window()
        path = self.directory / "defects.txt"
        np.savetxt(path, [0.25])
        with patch.object(self.module.FileDialogs, "open_file_dialog", side_effect=[path, None]):
            frame.on_import_masses(None)
            frame.on_import_masses(None)
        frame.on_add_mass(None)
        self.assertEqual(frame.masslistbox.get_list(), [0.25, 0.])
        frame.on_clear_masslist(None)
        dialog = Mock()
        with patch.object(self.module.masstools, "MassSelection", return_value=dialog):
            dialog.ShowModal.return_value = self.wx.ID_OK
            frame.config.masslist = []
            frame.on_oligomer_tools(None)
            self.assertEqual(frame.masslistbox.get_list(), [])
            frame.config.masslist = np.array([175., 225.])
            frame.config.kendrickmass = None
            frame.on_oligomer_tools(None)
            self.assertEqual(frame.masslistbox.get_list(), [])
            frame.config.kendrickmass = 100.
            dialog.ShowModal.return_value = self.wx.ID_CANCEL
            frame.on_oligomer_tools(None)
            self.assertEqual(frame.masslistbox.get_list(), [])
            dialog.ShowModal.return_value = self.wx.ID_OK
            frame.on_oligomer_tools(None)
            self.assertEqual(frame.masslistbox.get_list(), [0.75, 0.25])
            frame.xtype = 1
            frame.xdat = self.x - 0.5
            frame.on_oligomer_tools(None)
            self.assertEqual(frame.masslistbox.get_list(), [-25., 25.])
        frame.on_close(None)

    def test_plot_and_export_errors_are_reported_and_plots_clear(self):
        frame = self.window()
        frame.masslistbox.populate(self.x[:2])
        frame.ctlextract.SetSelection(0)
        for index in (1, 2, 5, 6):
            setattr(frame, f"plot{index}", Mock())
        frame.plot1.plotrefreshtop.side_effect = RuntimeError("extract line")
        frame.plot2.contourplot.side_effect = RuntimeError("extract grid")
        frame.plot5.plotrefreshtop.side_effect = RuntimeError("spectrum line")
        frame.plot6.contourplot.side_effect = RuntimeError("spectrum grid")
        frame.plot6.subplot1.get_ylim.side_effect = RuntimeError("overlay")
        output = StringIO()
        with redirect_stdout(output), patch.object(self.module.np, "savetxt", side_effect=OSError("disk")):
            frame.on_extract()
            frame.on_add_line(None)
            with patch.object(frame, "make_2d_plot", side_effect=RuntimeError("grid setup")):
                frame.make_ext_plots()
        for message in ("disk", "extract line", "extract grid", "spectrum line", "spectrum grid",
                        "overlay", "grid setup"):
            self.assertIn(message, output.getvalue())
        for plot in (frame.plot1, frame.plot2, frame.plot5, frame.plot6):
            plot.clear_plot.assert_called()

    def test_figure_menu_exports_available_plots_in_both_formats(self):
        frame = self.window()
        plots = [Mock(flag=False) for _ in range(4)]
        frame.plot1, frame.plot5, frame.plot6, frame.plot2 = plots
        menu = frame.GetMenuBar().GetMenu(0)
        for extension in ("png", "pdf"):
            item_id = menu.FindItem(f"Save Figures as {extension.upper()}")
            event = self.wx.CommandEvent(self.wx.EVT_MENU.typeId, item_id)
            self.assertTrue(frame.ProcessEvent(event))
            for plot in plots:
                plot.on_save_fig.assert_not_called()
                plot.flag = True
            self.assertTrue(frame.ProcessEvent(event))
            for index, plot in enumerate(plots, 1):
                assert_figure_exports(self, self.directory, (f"sample_MassDefectExtract{index}",),
                                      (extension,), save=plot.on_save_fig, event=event)
                plot.on_save_fig.reset_mock()
                plot.flag = False

    def test_species_list_preserves_fractional_reference_values(self):
        frame = self.window()
        frame.masslistbox.populate([0., 0.25, 0.55, 0.99])
        self.assertEqual(frame.masslistbox.get_list(), [0., 0.25, 0.55, 0.99])
