"""Modal dialog round trips with real wx controls."""

from importlib.util import find_spec
from pathlib import Path
import unittest
from unittest.mock import patch

from tests._test_support import has_gui_display


@unittest.skipUnless(find_spec("wx") and has_gui_display(), "wxPython requires a graphical display")
class TestMiscWindows(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx
        from unidec.modules import miscwindows

        cls.wx, cls.dialogs = wx, miscwindows
        cls.app = wx.GetApp() or wx.App(False)

    def finish(self, dialog, handler, expected):
        errors = []

        def close():
            try:
                handler(None)
            except Exception as exc:
                errors.append(exc)
                dialog.EndModal(self.wx.ID_ABORT)
                dialog.Destroy()

        self.wx.CallAfter(close)
        result = dialog.ShowModal()
        if errors:
            raise errors[0]
        self.assertEqual(result, expected)

    def test_additional_parameters_accept_and_cancel(self):
        from unidec.modules.unidecstructure import UniDecConfig

        config = UniDecConfig()
        config.filterwidth, config.zerolog = 3, -10
        for accept in (False, True):
            dialog = self.dialogs.AdditionalParameters(None)
            dialog.initialize_interface(config)
            self.assertEqual(dialog.inputbox7.GetValue(), "3")
            self.assertEqual(dialog.inputbox8.GetValue(), "-10")
            dialog.inputbox7.SetValue("7.5")
            dialog.inputbox8.SetValue("-12")
            if accept:
                self.finish(dialog, dialog.on_close, self.wx.ID_OK)
                self.assertEqual((config.filterwidth, config.zerolog), (7.5, -12))
            else:
                self.finish(dialog, dialog.on_close_cancel, self.wx.ID_CANCEL)
                self.assertEqual((config.filterwidth, config.zerolog), (3, -10))

    def test_single_double_and_multiple_values(self):
        for accept in (False, True):
            single = self.dialogs.SingleInputDialog(None, **({"width": 520} if accept else {}))
            self.assertEqual(single.width, 520 if accept else 400)
            single.initialize_interface("Single", "Name", "original")
            self.assertEqual(single.inputbox.GetValue(), "original")
            single.inputbox.SetValue("edited")

            double = self.dialogs.DoubleInputDialog(None)
            double.initialize_interface("Double", "First", "1", "Second", "2")
            self.assertEqual((double.inputbox.GetValue(), double.inputbox2.GetValue()), ("1", "2"))
            double.inputbox2.SetValue("3")

            multi = self.dialogs.MultiInputDialog(None)
            multi.initialize_interface(["Mass", "Charge"], defaultvalues=[12, 4] if accept else None)
            self.assertEqual([box.GetValue() for box in multi.inputboxes], ["12", "4"] if accept else ["", ""])
            multi.inputboxes[1].SetValue("5")

            for dialog in (single, double, multi):
                if accept:
                    self.finish(dialog, dialog.on_close, self.wx.ID_OK)
                else:
                    self.finish(dialog, dialog.on_close_cancel, self.wx.ID_CANCEL)
            self.assertEqual(single.value, "edited" if accept else None)
            self.assertEqual((double.value, double.value2), ("1", "3") if accept else (None, None))
            if accept:
                self.assertEqual(multi.values, ["12", "5"])

    def test_figure_export_settings_and_directory_picker(self):
        from unidec.modules.unidecstructure import UniDecConfig

        config = UniDecConfig()
        config.outfname = str(Path("original") / "spectrum")
        dialog = self.dialogs.SaveFigureDialog(None)
        dialog.initialize_interface(config)
        self.assertEqual((dialog.dirinput.GetValue(), dialog.headerbox.GetValue()), ("original", "spectrum"))
        with patch.object(self.wx, "DirDialog") as picker:
            picker.return_value.ShowModal.side_effect = [self.wx.ID_CANCEL, self.wx.ID_OK]
            picker.return_value.GetPath.return_value = "new folder"
            dialog.on_choose_dir(None)
            self.assertEqual(dialog.dirinput.GetValue(), "original")
            dialog.on_choose_dir(None)
            self.assertEqual(picker.return_value.Destroy.call_count, 2)
        dialog.extbox.SetValue("svg")
        dialog.dpibox.SetValue("300")
        dialog.tbox.SetValue(True)
        dialog.b1.SetValue("0.2")
        dialog.widebox.SetValue("8")
        self.finish(dialog, dialog.on_close, self.wx.ID_OK)
        self.assertEqual((dialog.directory, dialog.header, dialog.extension), ("new folder", "spectrum", "svg"))
        self.assertEqual((dialog.dpi, dialog.transparent), ("300", True))
        self.assertEqual(dialog.rect, [0.2, 0.11, 0.75, 0.8])

        dialog = self.dialogs.SaveFigureDialog(None)
        dialog.initialize_interface(config)
        dialog.extbox.SetValue("pdf")
        self.finish(dialog, dialog.on_close_cancel, self.wx.ID_CANCEL)
        self.assertIsNone(dialog.extension)

    def test_filenames_update_only_nonempty_fields(self):
        from unidec.modules.unidecstructure import UniDecConfig

        config = UniDecConfig()
        fields = dict(inputbox="infname", outputbox="outfname", confbox="confname",
                      massbox="mfile", manualbox="manualfile", peakbox="peaksfile",
                      matchbox="matchfile", obox="ofile", dirbox="dirname")
        for field in fields.values():
            setattr(config, field, "original_" + field)
        for mode in ("cancel", "blank", "replace"):
            dialog = self.dialogs.FileNameDialog(None)
            dialog.initialize_interface(config)
            for control, field in fields.items():
                box = getattr(dialog, control)
                self.assertEqual(box.GetValue(), getattr(config, field))
                box.SetValue("" if mode == "blank" else "new_" + field)
            if mode == "cancel":
                self.finish(dialog, dialog.on_close_cancel, self.wx.ID_CANCEL)
            else:
                self.finish(dialog, dialog.on_close, self.wx.ID_OK)
            for field in fields.values():
                self.assertEqual(getattr(config, field), ("new_" if mode == "replace" else "original_") + field)

    def test_notebook_tab_fits_plot(self):
        frame = self.wx.Frame(None)
        self.addCleanup(frame.Destroy)
        notebook = self.wx.Notebook(frame)
        tab = self.wx.Panel(notebook)
        notebook.AddPage(tab, "Spectrum")
        plot = self.wx.Panel(tab)
        self.dialogs.setup_tab_box(tab, plot)
        self.assertIs(tab.GetSizer().GetItem(0).GetWindow(), plot)
