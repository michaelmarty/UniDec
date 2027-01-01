import importlib.util
import os
import platform
import subprocess
import sys
import unittest
from pathlib import Path


UNIDEC_ROOT = Path(__file__).resolve().parents[1]


def _has_gui_display():
    if sys.platform.startswith("win") or sys.platform == "darwin":
        return True
    return bool(os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY"))


class TestUniDecStartupImports(unittest.TestCase):
    def test_unidec_import_defers_optional_workflows(self):
        script = """
import sys
import unidec.GUniDec

deferred_modules = (
    "UniDecImporter.ImporterFactory",
    "unidec.DataCollector",
    "unidec.ImportWizard",
    "unidec.metaunidec.mudstruct",
    "unidec.modules.Extract2D",
    "unidec.modules.GridDecon",
    "unidec.modules.MassDefects",
    "unidec.modules.fft_window",
    "unidec.modules.masstools",
    "unidec.modules.nativez",
    "unidec.modules.isolated_packages.score_window",
    "unidec.modules.isolated_packages.pdf_writer",
)
loaded_modules = [name for name in deferred_modules if name in sys.modules]
assert not loaded_modules, loaded_modules
"""
        result = subprocess.run(
            [sys.executable, "-c", script],
            cwd=UNIDEC_ROOT,
            capture_output=True,
            text=True,
            timeout=30,
        )
        self.assertEqual(result.returncode, 0, result.stderr)

    def _assert_not_loaded(self, statement, modules):
        script = f"import sys\n{statement}\nprint([name for name in {modules!r} if name in sys.modules])"
        result = subprocess.run([sys.executable, "-c", script], cwd=UNIDEC_ROOT, capture_output=True, text=True,
                                timeout=60)
        self.assertEqual((result.returncode, result.stdout.strip()), (0, "[]"), result.stderr)

    def test_launcher_loads_apps_and_libraries_only_on_click(self):
        self._assert_not_loaded("import unidec.Launcher", (
            "numpy", "scipy", "pandas", "matplotlib", "numba", "unidec.tools", "unidec.GUniDec", "unidec.UniChrom",
        ))

    @unittest.skipUnless(sys.version_info >= (3, 15), "Lazy imports need Python 3.15")
    def test_data_collector_loads_networkx_only_for_graphs(self):
        self._assert_not_loaded("import unidec.DataCollector", ("networkx",))


@unittest.skipUnless(_has_gui_display(), "wxPython requires a graphical display")
class TestMajorWindowLaunches(unittest.TestCase):
    def test_launcher_launches(self):
        self._assert_window_launches("unidec.Launcher", "UniDecLauncher", has_layout_switch=False)

    def test_unidec_launches(self):
        self._assert_window_launches("unidec.GUniDec", "UniDecApp", has_lazy_workflows=True,
                                     has_peak_picking_fields=True)

    def test_unidec_open_spectrum_replaces_plot_and_resets_run_state(self):
        script = """
import shutil
import tempfile
from pathlib import Path
from unittest.mock import patch

import numpy as np

from unidec.GUniDec import UniDecApp

source = Path("unidec", "bin", "Example Data", "ADH.txt")
with tempfile.TemporaryDirectory() as directory:
    spectrum = Path(directory, source.name)
    shutil.copyfile(source, spectrum)
    with (
        patch.object(UniDecApp, "on_load_default"),
        patch.object(UniDecApp, "read_recent", return_value=[]),
        patch.object(UniDecApp, "cleanup_recent_file"),
        patch.object(UniDecApp, "write_to_recent"),
    ):
        app = UniDecApp(ignore_args=True)
        view = app.view
        try:
            app.eng.config.procflag = 1
            view.plot1.plotrefreshtop([400, 401], [1, 2], nopaint=True)
            view.plot2.plotrefreshtop([1000, 1001], [1, 2], nopaint=True)
            status = view.GetStatusBar()
            status.SetStatusText("R² 0.95", 3)

            app.on_open_file(spectrum.name, str(spectrum.parent))

            data = app.eng.data.data2
            line, = view.plot1.subplot1.lines
            np.testing.assert_array_equal(line.get_xdata(), data[:, 0])
            np.testing.assert_array_equal(line.get_ydata(), data[:, 1])
            assert not view.plot2.flag
            assert app.eng.config.procflag == 0
            assert view.controls.udbutton.IsEnabled()
            assert status.GetStatusText(1) == f"File: {spectrum.name}"
            assert status.GetStatusText(2) == f"Data Length: {len(data)}"
            assert status.GetStatusText(3).strip() == "R²"
            assert status.GetStatusText(5) == "Ready"
        finally:
            view.Destroy()
            app.wx_app.Yield()
"""
        result = subprocess.run(
            [sys.executable, "-X", "utf8", "-"],
            input=script,
            cwd=UNIDEC_ROOT,
            capture_output=True,
            encoding="utf-8",
            timeout=60,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_unidec_im_launches(self):
        self._assert_window_launches("unidec.UniDecIM", "UniDecIMApp", has_suppression_controls=True)

    def test_metaunidec_launches(self):
        self._assert_window_launches("unidec.MetaUniDec", "UniDecApp", has_suppression_controls=True,
                                     has_chrom_width=False, has_peak_picking_fields=True)

    def test_metaunidec_isolates_selected_spectrum(self):
        script = """
import shutil
import tempfile
from pathlib import Path
from unittest.mock import patch

import numpy as np
import wx

from unidec.MetaUniDec import UniDecApp

source = Path("tests", "fixtures", "historical_8_2_1", "metaunidec-8.2.1-project.hdf5")
with tempfile.TemporaryDirectory() as directory:
    project = Path(directory, source.name)
    shutil.copyfile(source, project)
    with (
        patch.object(UniDecApp, "read_recent", return_value=[]),
        patch.object(UniDecApp, "cleanup_recent_file"),
        patch.object(UniDecApp, "write_to_recent"),
    ):
        app = UniDecApp(ignore_args=True)
        view = app.view
        try:
            app.open_file(str(project))
            panel = view.ypanel
            assert panel.list.GetItemCount() == 2
            assert len(view.plot1.subplot1.lines) == 2
            assert panel.list.GetItemText(1, 3) == "high.txt"
            expected = app.eng.data.spectra[1].data2.copy()
            panel.list.Select(1)

            event = wx.CommandEvent(wx.EVT_MENU.typeId, int(panel.popupID5))
            assert panel.GetEventHandler().ProcessEvent(event)

            assert panel.list.GetItemCount() == 1
            assert panel.list.GetItemText(0, 3) == "high.txt"
            assert [s.ignore for s in app.eng.data.spectra] == [1, 0]
            np.testing.assert_array_equal(app.eng.data.data2, expected)
            line, = view.plot1.subplot1.lines
            np.testing.assert_array_equal(line.get_xdata(), expected[:, 0])
            np.testing.assert_array_equal(line.get_ydata(), expected[:, 1])
        finally:
            view.Destroy()
            app.wx_app.Yield()
"""
        result = subprocess.run(
            [sys.executable, "-X", "utf8", "-"],
            input=script,
            cwd=UNIDEC_ROOT,
            capture_output=True,
            encoding="utf-8",
            timeout=60,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    @unittest.skipUnless(
        importlib.util.find_spec("isogen") is not None
        and importlib.util.find_spec("isogen.protein_mods") is not None,
        "IsoDecGUI requires pyisogen with isogen.protein_mods",
    )
    def test_isodec_mz_bounds(self):
        self._assert_window_launches("unidec.IsoDecGUI", "IsoDecPres", has_layout_switch=False)

    def test_unichrom_launches(self):
        self._assert_window_launches("unidec.UniChrom", "ChromApp", has_suppression_controls=True,
                                     has_chrom_width=True, has_chrom_spectrum_menu=True, has_layout_switch=False)

    @unittest.skipUnless(
        sys.platform == "win32" and platform.machine().lower() in {"amd64", "x86_64", "x64"},
        "Packaged Thermo RAW reader requires Windows x64",
    )
    def test_unichrom_selection_event_plots_average_for_selected_scans(self):
        script = """
import tempfile
from unittest.mock import patch

import numpy as np

from tests._test_support import copy_unidec_example
from unidec.UniChrom import ChromApp

with tempfile.TemporaryDirectory() as directory:
    source = copy_unidec_example(directory, "UniChrom", "SEC_Native_Bispecific_Special.raw")
    with (
        patch.object(ChromApp, "read_recent", return_value=[]),
        patch.object(ChromApp, "cleanup_recent_file"),
        patch.object(ChromApp, "write_to_recent"),
    ):
        app = ChromApp(ignore_args=True)
        try:
            app.open_file(str(source))
            reader = app.eng.chromdat
            for first in (len(reader.times) // 3, len(reader.times) // 2):
                last = first + 3
                scans = [int(reader.scans[first]), int(reader.scans[last])]
                times = [float(reader.times[first]), float(reader.times[last])]
                expected = reader.get_avg_scan(scan_range=scans)
                assert expected.size

                app.view.plotc.on_scans_selected(*times)

                assert app.eng.scans[:2] == scans
                np.testing.assert_allclose(app.eng.scans[2:], times)
                line, = app.view.plotm.subplot1.lines
                np.testing.assert_array_equal(line.get_xdata(), expected[:, 0])
                np.testing.assert_array_equal(line.get_ydata(), expected[:, 1])
                assert app.view.GetStatusBar().GetStatusText(2) == f"Scans: {scans[0]} to {scans[1]}"
        finally:
            if app.eng.chromdat is not None:
                app.eng.chromdat.close()
            app.view.Destroy()
            app.wx_app.Yield()
"""
        result = subprocess.run(
            [sys.executable, "-X", "utf8", "-"],
            input=script,
            cwd=UNIDEC_ROOT,
            capture_output=True,
            encoding="utf-8",
            timeout=60,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_unichrom_post_fit_controls_round_trip_an_embedded_kernel(self):
        script = """
import tempfile
from pathlib import Path
from unittest.mock import patch

import h5py
import numpy as np
import wx

from unidec.UniChrom import ChromApp
from unidec.modules.isolated_packages import FileDialogs

with patch.object(ChromApp, "on_load_default"):
    app = ChromApp(ignore_args=True)
try:
    controls = app.view.controls
    button = controls.doubledec_kernel_button
    assert button.GetLabel() == "Open Kernel..."
    assert not controls.ctldoubledec.GetValue()
    event = wx.CommandEvent(wx.EVT_BUTTON.typeId, button.GetId())
    event.SetEventObject(button)
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        kernel_path = root / "kernel.txt"
        kernel = np.array([[100, .1], [101, 1.], [102, .2]])
        np.savetxt(kernel_path, kernel)
        with patch.object(FileDialogs, "open_file_dialog", return_value=str(kernel_path)):
            assert button.GetEventHandler().ProcessEvent(event)
        assert button.GetLabel() == "Replace Kernel..."
        np.testing.assert_array_equal(app.eng.config.kerneldata, kernel)

        invalid = root / "invalid.txt"
        np.savetxt(invalid, [[100, .2], [100, 1.]])
        with (
            patch.object(FileDialogs, "open_file_dialog", return_value=str(invalid)),
            patch.object(wx, "MessageBox") as message,
        ):
            assert button.GetEventHandler().ProcessEvent(event)
            message.assert_called_once()
        with patch.object(FileDialogs, "open_file_dialog", return_value=None):
            assert button.GetEventHandler().ProcessEvent(event)
        np.testing.assert_array_equal(app.eng.config.kerneldata, kernel)

        controls.ctldoubledec.SetValue(True)
        controls.ctlrescale_newblur.SetValue(False)
        controls.ctlorbimode.SetValue(True)
        project = root / "project.hdf5"
        app.export_config(str(project))
        with h5py.File(project, "r") as hdf:
            config = hdf["config"]
            assert bool(config.attrs["doubledec"])
            assert config.attrs["rescale_newblur"] == 0
            assert config.attrs["orbimode"] == 1
            np.testing.assert_array_equal(config["doubledec_kernel"][:], kernel)
        kernel_path.unlink()
        controls.ctldoubledec.SetValue(False)
        controls.ctlrescale_newblur.SetValue(True)
        controls.ctlorbimode.SetValue(False)
        app.import_config(str(project))
        assert controls.ctldoubledec.GetValue()
        assert not controls.ctlrescale_newblur.GetValue()
        assert controls.ctlorbimode.GetValue()
        np.testing.assert_array_equal(app.eng.config.kerneldata, kernel)
finally:
    app.view.Destroy()
    app.wx_app.Yield()
"""
        result = subprocess.run(
            [sys.executable, "-X", "utf8", "-"],
            input=script,
            cwd=UNIDEC_ROOT,
            capture_output=True,
            encoding="utf-8",
            timeout=60,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_ucd_launches_without_full_stack_button(self):
        self._assert_window_launches("unidec.UniDecCD", "UniDecCDApp", False, has_peak_picking_fields=True)

    def test_uccd_launches_with_full_stack_button(self):
        self._assert_window_launches("unidec.UniChromCD", "UniChromCDApp", True,
                                     has_cd_chromatogram_type=True)

    def test_uccd_raw_and_demultiplexed_time_selection_update_histograms_and_overlays(self):
        script = """
import tempfile
from unittest.mock import patch

import numpy as np
import wx

from pathlib import Path
from tests._test_support import configure_synthetic_cd_events, synthetic_cd_events
from unidec.UniChromCD import UniChromCDApp

with tempfile.TemporaryDirectory() as directory:
    source = Path(directory, "scans.npz")
    np.savez(source, data=synthetic_cd_events())
    with (
        patch.object(UniChromCDApp, "on_load_default"),
        patch.object(UniChromCDApp, "read_recent", return_value=[]),
        patch.object(UniChromCDApp, "cleanup_recent_file"),
        patch.object(UniChromCDApp, "write_to_recent"),
    ):
        app = UniChromCDApp(ignore_args=True)
        try:
            with patch.object(app, "on_dataprep_button"):
                app.on_open_file(source.name, str(source.parent))
            configure_synthetic_cd_events(app.eng)
            app.eng.config.startz, app.eng.config.endz = -1, -4
            app.eng.config.HTmaxscans = 2
            app.view.import_config_to_gui()
            app.on_dataprep_button()
            eng = app.eng
            tic = app.view.plottic
            eng.process_data_scans()
            totals = eng.fullhstack.sum(axis=(1, 2))
            peak = np.argmax(totals)
            selected_time = eng.fulltime[peak]
            left, right = selected_time - 0.001, selected_time + 0.001
            included = (eng.fulltime >= left) & (eng.fulltime <= right)
            expected = eng.fullhstack[included].sum(axis=0)
            assert expected.sum() == 20
            assert totals.sum() == 30
            tic.subplot1.set_xlim(left, right)
            with patch.object(wx, "GetKeyState", return_value=False):
                tic.on_scans_selected(left, right)

            np.testing.assert_array_equal(eng.harray, expected)
            np.testing.assert_array_equal(eng.data.data2, np.column_stack((eng.mz, expected.sum(axis=0))))
            assert app.view.plot1.flag
            rectangle, = [patch for patch in tic.subplot1.patches if patch.get_facecolor()[:3] == (1, 0, 0)]
            np.testing.assert_allclose([rectangle.get_x(), rectangle.get_width()], [left, right - left])
            tic = app.view.plotdecontic
            with patch.object(app, "run_all_ht") as run_all:
                tic.on_scans_selected(1, 2)
                run_all.assert_called_once_with()

            eng.decontime = np.arange(4.)
            stack = np.zeros((4, len(eng.ztab), len(eng.mz)), dtype=complex)
            charge, mz = np.unravel_index(eng.topharray.argmax(), eng.topharray.shape)
            other_mz = (mz + 1) % len(eng.mz)
            stack[:, charge, mz] = [20, -2 + 10j, 7 + 3j, 40]
            stack[1:3, charge, other_mz] = [1, -3 + 5j]
            eng.fullhstack_ht = stack
            raw_tic = np.column_stack((eng.fulltime, eng.fullhstack.sum(axis=(1, 2))))
            eng.cc.add_chromatogram(raw_tic, decondat=np.column_stack((eng.decontime, [20, 2, 4, 40])),
                                     label="DM_TIC", color="gold")
            app.showht = True
            app.plot_chromatograms()
            tic.subplot1.set_xlim(1, 2)

            before = eng.harray.copy()
            with patch.object(wx, "GetKeyState", return_value=True):
                tic.on_scans_selected(1, 2)
            np.testing.assert_array_equal(eng.harray, before)

            with patch.object(wx, "GetKeyState", return_value=False):
                tic.on_scans_selected(1, 2)
            expected = np.zeros_like(before)
            expected[charge, mz] = 5
            np.testing.assert_array_equal(eng.harray, expected)
            np.testing.assert_array_equal(eng.data.data2, np.column_stack((eng.mz, expected.sum(axis=0))))
            assert app.view.plot1.flag
            rectangle, = [patch for patch in tic.subplot1.patches if patch.get_facecolor()[:3] == (1, 0, 0)]
            np.testing.assert_allclose([rectangle.get_x(), rectangle.get_y(), rectangle.get_width()], [1, 0, 1])
        finally:
            if app.eng.importer is not None:
                app.eng.importer.close()
            app.view.Destroy()
            app.wx_app.Yield()
"""
        result = subprocess.run(
            [sys.executable, "-X", "utf8", "-"],
            input=script,
            cwd=UNIDEC_ROOT,
            capture_output=True,
            encoding="utf-8",
            timeout=60,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def _assert_window_launches(self, module_name, class_name, has_full_stack_button=None,
                                has_suppression_controls=False, has_layout_switch=True,
                                has_chrom_width=None, has_chrom_spectrum_menu=False,
                                has_lazy_workflows=False, has_cd_chromatogram_type=False,
                                has_peak_picking_fields=False):
        """Construct a window in an isolated process without entering its event loop."""
        script = f"""
import importlib
from unittest.mock import patch
import wx

module = importlib.import_module({module_name!r})
app_type = getattr(module, {class_name!r})
if {module_name!r} == "unidec.IsoDecGUI":
    with patch.object(app_type, "on_open_file"):
        app = app_type()
else:
    with patch.object(app_type, "on_load_default", create={module_name!r} == "unidec.Launcher"):
        app = app_type(ignore_args=True)
try:
    assert app.view is not None
    menu_bar = app.view.GetMenuBar()
    help_menu = menu_bar.GetMenu(menu_bar.FindMenu("Help"))
    assert help_menu.FindItem("Documentation") != wx.NOT_FOUND, "Missing Documentation menu item"
    windows = [app.view]
    for window in windows:
        windows.extend(window.GetChildren())
        if hasattr(window, "spec"):
            assert window.GetToolTipText(), f"No tooltip for {{window.spec.attribute}}"
    if {has_lazy_workflows!r}:
        from tests.test_parameter_panels import check_lazy_workflows
        check_lazy_workflows(app)
    if {has_layout_switch!r}:
        frame = app.view
        assert hasattr(frame.menu, "menufliptabbed"), "Missing layout menu item"
        initial_layout = frame.tabbed
        side_panels = [(name, getattr(frame, name)) for name in ("controls", "peakpanel", "chrompanel", "ypanel")
                       if hasattr(frame, name)]
        menu_item = frame.menu.menufliptabbed
        bar = frame.GetStatusBar()
        plot_names = list(frame.plotnames)
        dimensions = frame.GetSize()
        edit = frame.controls.ctlmasslb
        edit.ChangeValue("876.5")
        scan_ranges = []

        def record_scan(event):
            scan_ranges.append((event.smin, event.smax))

        with (
            patch.object(app, "on_replot") as replot,
            patch.object(app, "on_select_time_range", record_scan, create=True),
        ):
            for layout in (1 - initial_layout, initial_layout):
                previous = frame.plotpanel
                event = wx.CommandEvent(wx.EVT_MENU.typeId, menu_item.GetId())
                assert frame.GetEventHandler().ProcessEvent(event)
                app.wx_app.Yield()
                replot.assert_called_once()
                replot.reset_mock()
                assert app.view is frame and frame.GetSize() == dimensions and frame.GetStatusBar() is bar
                assert all(getattr(frame, name) is panel for name, panel in side_panels)
                assert edit.GetValue() == "876.5" and frame.menu.menufliptabbed is menu_item
                assert frame.tabbed == layout and frame.plotnames == plot_names
                assert frame.plotpanel is not previous and not previous
                assert frame.plotpanel.IsShown()
                if layout:
                    assert isinstance(frame.plotpanel, wx.Notebook)
                    assert frame.plotpanel.GetPageCount() == len(plot_names)
                    assert menu_item.GetItemLabel() == "Switch to Single Plot Window"
                else:
                    assert not isinstance(frame.plotpanel, wx.Notebook)
                    assert menu_item.GetItemLabel() == "Switch to Tabbed Plots Mode"
                assert all(plot.cursor_callback == frame.on_motion for plot in frame.plots)
                if hasattr(frame, "chrompanel"):
                    frame.plottic.on_scans_selected(0, 2)
                    assert scan_ranges == [(0, 2)]
                    scan_ranges.clear()
finally:
    app.view.Destroy()
    app.wx_app.Yield()
"""

        result = subprocess.run(
            [sys.executable, "-X", "utf8", "-"],
            input=script,
            cwd=UNIDEC_ROOT,
            capture_output=True,
            encoding="utf-8",
            timeout=120,
        )

        self.assertEqual(
            result.returncode,
            0,
            f"{module_name}.{class_name} failed to launch.\n"
            f"stdout:\n{result.stdout}\n"
            f"stderr:\n{result.stderr}",
        )


if __name__ == "__main__":
    unittest.main()
