"""Exercise window-owned plot callbacks and native wx event routes."""

from importlib.util import find_spec
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np

from tests._test_support import has_gui_display


HAS_GUI = find_spec("wx") and has_gui_display()


@unittest.skipUnless(HAS_GUI, "wxPython requires a graphical display")
class TestPlotEventRoutes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx
        from unidec import GUniDec, MetaUniDec, UniChrom, UniChromCD, UniDecCD, UniDecIM
        from unidec.modules.plotting import PlottingWindow

        cls.wx = wx
        cls.plotting = PlottingWindow
        cls.app = wx.App(False)
        cls.addClassCleanup(cls.app.Destroy)
        cls.ms = GUniDec.UniDecApp
        cls.im = UniDecIM.UniDecIMApp
        cls.cd = UniDecCD.UniDecCDApp
        cls.chrom = UniChrom.ChromApp
        cls.chrom_cd = UniChromCD.UniChromCDApp
        cls.meta = MetaUniDec.UniDecApp

    def setUp(self):
        self.frame = self.wx.Frame(None)
        self.addCleanup(self.app.Yield)
        self.addCleanup(self.frame.Destroy)

    def make_presenter(self, presenter_type):
        # Reuse the test's wx.App and bypass user defaults and recent-file I/O.
        from unidec.modules.unidec_presbase import UniDecPres

        presenter = presenter_type.__new__(presenter_type)
        with patch.object(self.wx, "App", return_value=self.app):
            UniDecPres.__init__(presenter, ignore_args=True)
        with patch.multiple(presenter, read_recent=Mock(return_value=[]), cleanup_recent_file=Mock(),
                            on_load_default=Mock()), patch.dict("os.environ", {"UNIDEC_GUI_BRIDGE_FILE": ""}):
            presenter.init(ignore_args=True)
        self.addCleanup(self.destroy_presenter, presenter)
        return presenter

    def destroy_presenter(self, presenter):
        window = presenter.view
        if window and not window.IsBeingDeleted():
            window.Destroy()
            self.app.Yield()
        presenter.view = None

    def make_plot(self, **kwargs):
        plot = self.plotting.PlottingWindowBase(self.frame, **kwargs)
        axes = plot.figure.add_subplot()
        axes.plot([0, 1, 2], [0, 2, 3])
        return plot, axes

    def right_click(self, plot, double=False):
        # Drive the same ZoomBox handoff as a right-button press on the canvas.
        axes = plot.figure.axes[0]
        xmin, xmax = axes.get_xlim()
        ymin, ymax = axes.get_ylim()
        plot.setup_zoom([axes], "box", data_lims=(xmin, ymin, xmax, ymax))
        plot.zoom.press(SimpleNamespace(inaxes=axes, button=3, dblclick=double))

    def test_plot_routes_for_each_presenter_and_layout(self):
        for presenter_type in (self.ms, self.im, self.cd, self.chrom, self.chrom_cd, self.meta):
            presenter = None
            for width, tabbed in ((960, 1), (1920, 0)):
                with self.subTest(presenter=presenter_type.__module__, width=width), \
                        patch.object(self.wx, "GetDisplaySize", return_value=self.wx.Size(width, 800)):
                    if presenter is None:
                        presenter = self.make_presenter(presenter_type)
                    elif presenter_type is not self.chrom:
                        presenter.view.set_plot_layout(tabbed)
                    view = presenter.view
                    if presenter_type is not self.chrom:
                        self.assertEqual(view.tabbed, tabbed)
                    expected = {}
                    if presenter_type in (self.ms, self.im):
                        expected[view.plot2] = {"integrate_callback": presenter.on_integrate}
                    if presenter_type is not self.chrom_cd:
                        expected[view.plot1] = {"mzlimits_callback": presenter.on_get_mzlimits}
                    else:
                        expected[view.plot1] = {}
                    if presenter_type in (self.ms, self.im, self.cd, self.chrom_cd):
                        expected[view.plot1]["smash_callback"] = presenter.on_smash
                    if presenter_type in (self.ms, self.im, self.meta):
                        expected[view.plot1]["left_click_callback"] = presenter.on_left_click

                    status = view.GetStatusBar()
                    text = "x=1.0000 y=2.00" if presenter_type is self.chrom else "x=1.00 y=2.00"
                    for plot in view.plots:
                        for callback in ("integrate_callback", "smash_callback", "mzlimits_callback",
                                         "left_click_callback"):
                            self.assertEqual(getattr(plot, callback), expected.get(plot, {}).get(callback))
                        plot.on_newxy(1, 2)
                        self.assertEqual(status.GetStatusText(6), text)
                        status.SetStatusText("", 6)

    def test_cursor_from_all_zoom_modes_reaches_status_bars(self):
        from unidec.DataCollector import DataCollector
        from unidec.metaunidec.ultrameta import DataCollector as MetaDataCollector

        main = self.make_presenter(self.ms).view
        chrom = self.make_presenter(self.chrom).view
        collector = DataCollector(self.frame, "Data Collector")
        meta_collector = MetaDataCollector(self.frame, "Meta Data Collector")
        windows = ((main, main.plot1, 6, "x=12.35 y=6.79"), (chrom, chrom.plotc, 6, "x=12.3456 y=6.79"),
                   (collector, collector.plot1, 1, "x=12.3456 y=6.79"),
                   (meta_collector, meta_collector.plot2, 1, "x=12.3456 y=6.79"))
        for owner, plot, field, expected in windows:
            axes = plot.figure.add_subplot()
            axes.plot([0, 1, 2], [0, 2, 3])
            for mode in ("box", "span", "fixed_span"):
                with self.subTest(window=type(owner).__module__, mode=mode):
                    for window, _, status_field, _ in windows:
                        window.SetStatusText("", status_field)
                    plot.setup_zoom([axes], mode)
                    plot.zoom.onmove(SimpleNamespace(xdata=12.3456, ydata=6.789, inaxes=axes, button=None))
                    plot.zoom.onmove(SimpleNamespace(xdata=None, ydata=None, inaxes=None, button=None))
                    for window, _, status_field, _ in windows:
                        self.assertEqual(window.GetStatusBar().GetStatusText(status_field),
                                         expected if window is owner else "")

    def test_mzlimits_updates_the_presenter_with_current_plot_limits(self):
        for presenter_type in (self.ms, self.im, self.cd, self.chrom, self.meta):
            with self.subTest(presenter=presenter_type.__module__):
                presenter = self.make_presenter(presenter_type)
                plot = presenter.view.plot1
                axes = plot.figure.add_subplot()
                plot.subplot1 = axes
                axes.set_xlim(10, 20)
                prep = Mock()
                with patch.object(presenter, "on_dataprep_button", prep):
                    with patch.object(self.wx, "GetKeyState", return_value=False):
                        self.right_click(plot)
                    self.assertEqual(presenter.view.controls.ctlminmz.GetValue(), "10.0")
                    self.assertEqual(presenter.view.controls.ctlmaxmz.GetValue(), "20.0")
                    prep.assert_called_once_with()
                    with patch.object(self.wx, "GetKeyState", return_value=True):
                        self.right_click(plot)
                    prep.assert_called_once_with()

    def test_integrate_reaches_ms_and_im_presenters(self):
        for presenter_type in (self.ms, self.im):
            with self.subTest(presenter=presenter_type.__module__):
                presenter = self.make_presenter(presenter_type)
                plot = presenter.view.plot2
                plot.figure.add_subplot()
                with patch.multiple(presenter, export_config=Mock(), makeplot2=Mock(), makeplot6=Mock()), \
                        patch.multiple(presenter.eng, autointegrate=Mock(), normalize_peaks=Mock()), \
                        patch("unidec.GUniDec.np.savetxt") as save:
                    self.right_click(plot)
                    presenter.eng.autointegrate.assert_called_once_with()
                    presenter.eng.normalize_peaks.assert_called_once_with()
                    self.assertTrue(save.call_args.args[0].endswith("peak_areas.dat"))
                    presenter.makeplot6.assert_called_once_with(1, show="integral")

    def test_smash_preserves_control_gate_and_mode_specific_effects(self):
        for presenter_type in (self.ms, self.im, self.cd, self.chrom_cd):
            with self.subTest(presenter=presenter_type.__module__):
                presenter = self.make_presenter(presenter_type)
                plot = presenter.view.plot1
                plot.subplot1 = plot.figure.add_subplot()
                plot.subplot1.set_xlim(10, 20)
                data = np.array([[10., 1.], [15., 2.], [20., 3.]])
                with patch.multiple(presenter, export_config=Mock(), warn=Mock(), on_dataprep_button=Mock()), \
                        patch.object(self.wx, "GetKeyState", return_value=False) as key, \
                        patch("unidec.GUniDec.ud.dataexport") as export:
                    self.right_click(plot, double=True)
                    presenter.export_config.assert_not_called()
                    key.return_value = True
                    if presenter_type in (self.ms, self.im):
                        presenter.eng.data.data2 = data
                        self.right_click(plot, double=True)
                        np.testing.assert_array_equal(data[:, 1], [1, 0, 3])
                        export.assert_called_once()
                    else:
                        self.right_click(plot, double=True)
                        self.assertEqual(presenter.eng.config.smashrange, (10, 20))
                        presenter.on_dataprep_button.assert_called_once_with()
                    presenter.export_config.assert_called_once_with(None)
                    presenter.warn.assert_called_once()

    def test_meta_left_click_uses_two_peaks_and_ms_handler_is_a_no_op(self):
        meta = self.make_presenter(self.meta)
        other = self.make_presenter(self.meta)
        spectrum = np.array([[100., 1.], [120., 2.]])
        meta.eng.data.data2 = spectrum
        other.eng.data.data2 = spectrum
        other.view.plot1.x1 = other.view.plot1.x2 = None
        plot = meta.view.plot1
        plot.subplot1 = plot.figure.add_subplot()
        plot.subplot1.set_xlim(90, 130)
        plot.x1 = plot.x2 = None
        plot.mlist = []
        plot.colors = []
        plot.setup_zoom([plot.subplot1], "box", data_lims=(90, 0, 130, 3))
        control = False
        with patch.object(self.wx, "GetKeyState", side_effect=lambda key: control and key == self.wx.WXK_CONTROL), \
                patch("unidec.MetaUniDec.ud.solve_for_mass", return_value=(600., 6, 5)) as solve:
            for x, y in spectrum:
                event = SimpleNamespace(inaxes=plot.subplot1, button=1, xdata=x, ydata=y)
                plot.zoom.press(event)
                plot.zoom.release(event)
                control = True
            solve.assert_called_once_with(100., 120., adductmass=meta.eng.config.adductmass)
            self.assertEqual(plot.mlist, [600.])
            self.assertIsNone(plot.x1)
            self.assertIsNone(plot.x2)
            self.assertEqual(meta.view.GetStatusBar().GetStatusText(5), "Mass=600.00 z=6, 5")
            self.assertIsNone(other.view.plot1.x1)
            self.assertIsNone(other.view.plot1.x2)
        for presenter_type in (self.ms, self.im):
            self.assertIsNone(presenter_type.on_left_click(presenter_type.__new__(presenter_type), 100., 1.))

    def test_imaging_integrate_from_either_plot_uses_plot2_region_once(self):
        from unidec.metaunidec.image_plotter import ImagingWindow

        imaging = ImagingWindow(self.frame)
        data = SimpleNamespace(var1=[0, 1, 2], var2=[0, 1, 2],
                               massdat=np.array([[100., 0.], [200., 0.]]),
                               mzdat=np.array([[10., 0.], [20., 0.]]),
                               massgrid=np.array([[[100., a], [200., b]] for a, b in ((1, 2), (3, 4), (8, 9))]),
                               mzgrid=np.array([[[10., a], [20., b]] for a, b in ((2, 4), (6, 8), (16, 18))]))
        with patch.object(imaging, "extract"):
            imaging.init(data)
        imaging.plot2.subplot1 = imaging.plot2.figure.add_subplot()
        imaging.plot2.subplot1.set(xlim=(-0.1, 1), ylim=(-0.1, 1))
        imaging.plot5.subplot1 = imaging.plot5.figure.add_subplot()
        imaging.plot5.subplot1.set(xlim=(1, 2), ylim=(1, 2))
        for plot in (imaging.plot2, imaging.plot5):
            with self.subTest(plot=plot.GetId()), patch.object(imaging.plot3, "plotrefreshtop") as refresh:
                self.right_click(plot)
                refresh.assert_called_once()
                np.testing.assert_array_equal(imaging.region_massdat, [[100, 4], [200, 6]])
                np.testing.assert_array_equal(imaging.region_mzdat, [[10, 8], [20, 12]])

    def test_right_click_prefers_integrate_and_keeps_local_wx_dispatch_order(self):
        calls = []

        def on_mzlimits():
            calls.append("mzlimits")

        def on_integrate():
            calls.append("integrate")

        def on_smash():
            calls.append("smash")

        def on_wx(event):
            calls.append((type(event), event.GetId()))

        for integrate, smash, double, enabled, expected in (
                (1, 1, True, True, ["integrate"]),
                (1, 1, True, False, []),
                (0, 1, True, True, ["smash"]),
                (0, 1, False, True, ["mzlimits", self.plotting.ScanSelectedEvent]),
                (0, 1, False, False, [self.plotting.ScanSelectedEvent]),
                (0, 2, True, True, [self.plotting.MZLimitsEvent]),
                (0, 0, False, True, [self.plotting.ScanSelectedEvent])):
            with self.subTest(integrate=integrate, smash=smash, double=double):
                calls.clear()
                plot, _ = self.make_plot(integrate=integrate, smash=smash)
                if enabled:
                    plot.mzlimits_callback = on_mzlimits
                    plot.integrate_callback = on_integrate
                    plot.smash_callback = on_smash
                self.frame.Bind(plot.EVT_MZLIMITS, on_wx, plot)
                self.frame.Bind(plot.EVT_SCANS_SELECTED, on_wx, plot)
                self.right_click(plot, double)
                self.assertEqual(calls, [entry if isinstance(entry, str) else (entry, plot.GetId())
                                         for entry in expected])

    def test_chromatogram_selection_reaches_bound_presenter(self):
        presenter = self.make_presenter(self.chrom)
        plot = presenter.view.plotc
        axes = plot.figure.add_subplot()
        axes.plot([1, 2, 3], [0, 5, 1])
        plot.setup_zoom([axes], "fixed_span")
        with patch.object(presenter, "on_selection") as select:
            plot.zoom.press(SimpleNamespace(xdata=3, inaxes=axes, button=1))
            plot.zoom.release(SimpleNamespace(xdata=1, inaxes=axes, button=1))
            select.assert_called_once_with(1, 3)

    def test_chromcd_local_events_use_the_bound_plot_and_preserve_payloads(self):
        presenter = self.make_presenter(self.chrom_cd)
        view = presenter.view
        for plot, limits in ((view.plot1, (10, 20)), (view.plot2, (30, 40)),
                             (view.plot5, (50, 60)), (view.plottic, (1, 2)), (view.plotdecontic, (3, 4))):
            plot.subplot1 = plot.figure.add_subplot()
            plot.subplot1.plot(limits, [1, 2])
            plot.subplot1.set(xlim=limits, ylim=(2, 5))
        view.plot2.kdnorm = view.plot5.kdnorm = 1000
        with patch.object(self.wx, "GetKeyState", return_value=False), \
                patch.multiple(presenter, export_config=Mock(), add_eic=Mock(), add_mass_eic=Mock(),
                               select_time_range=Mock(), run_all_ht=Mock()):
            self.right_click(view.plot1)
            self.assertEqual(presenter.add_eic.call_args.args, ((10, 20), (2, 5)))
            self.right_click(view.plot2)
            np.testing.assert_array_equal(presenter.add_mass_eic.call_args.args[0], [30000, 40000])
            self.assertEqual(len(presenter.add_mass_eic.call_args.args), 1)
            self.right_click(view.plot5)
            np.testing.assert_array_equal(presenter.add_mass_eic.call_args.args[0], [50000, 60000])
            np.testing.assert_array_equal(presenter.add_mass_eic.call_args.args[1], [2, 5])
            self.right_click(view.plottic)
            presenter.select_time_range.assert_called_once_with(range=(1, 2), raw=True)
            self.right_click(view.plotdecontic)
            presenter.run_all_ht.assert_called_once_with()

            sarray = np.array([1, 2, 3, 4])
            view.plot1.on_swoop_drag(sarray)
            self.assertIs(presenter.eng.sarray, sarray)
            self.assertIs(presenter.add_eic.call_args.kwargs["sarray"], sarray)

    def test_click_actions_stay_local_and_survive_other_window_exit(self):
        first = self.make_presenter(self.ms)
        second = self.make_presenter(self.ms)
        self.frame.Show()
        second.view.SetStatusText("", 6)
        first.view.plot1.on_newxy(1, 2)
        self.assertEqual(first.view.GetStatusBar().GetStatusText(6), "x=1.00 y=2.00")
        self.assertEqual(second.view.GetStatusBar().GetStatusText(6), "")
        second.view.plot2.on_newxy(5, 6)
        self.assertEqual(second.view.GetStatusBar().GetStatusText(6), "x=5.00 y=6.00")
        self.assertEqual(first.view.GetStatusBar().GetStatusText(6), "x=1.00 y=2.00")
        standalone_plot, _ = self.make_plot()
        standalone_plot.on_newxy(7, 8)
        self.assertEqual(first.view.GetStatusBar().GetStatusText(6), "x=1.00 y=2.00")
        self.assertEqual(second.view.GetStatusBar().GetStatusText(6), "x=5.00 y=6.00")

        for presenter, limits in ((first, (10, 20)), (second, (30, 40))):
            plot = presenter.view.plot1
            plot.subplot1 = plot.figure.add_subplot()
            plot.subplot1.set_xlim(limits)
            presenter.view.plot2.figure.add_subplot()

        with patch.object(self.wx, "GetKeyState", return_value=False) as key, \
                patch.multiple(first, on_dataprep_button=Mock(), export_config=Mock()), \
                patch.multiple(second, on_dataprep_button=Mock(), export_config=Mock(), warn=Mock(),
                               makeplot2=Mock(), makeplot6=Mock()), \
                patch.object(first.eng, "autointegrate") as integrate_first, \
                patch.multiple(second.eng, autointegrate=Mock(), normalize_peaks=Mock()), \
                patch("unidec.GUniDec.np.savetxt"), patch("unidec.GUniDec.ud.dataexport"):
            self.right_click(second.view.plot1)
            first.on_dataprep_button.assert_not_called()
            second.on_dataprep_button.assert_called_once_with()
            self.assertEqual(second.view.controls.ctlminmz.GetValue(), "30.0")
            self.right_click(second.view.plot2)
            integrate_first.assert_not_called()
            second.eng.autointegrate.assert_called_once_with()
            key.return_value = True
            data = np.array([[30., 1.], [35., 2.], [40., 3.]])
            second.eng.data.data2 = data.copy()
            self.right_click(second.view.plot1, double=True)
            first.export_config.assert_not_called()
            np.testing.assert_array_equal(second.eng.data.data2[:, 1], [1, 0, 3])

            closed_plot = first.view.plot1
            first.view.on_exit()
            self.app.Yield()
            self.assertFalse(first.view)
            second.view.plot1.on_newxy(3, 4)
            self.assertEqual(second.view.GetStatusBar().GetStatusText(6), "x=3.00 y=4.00")
            self.assertIsNone(closed_plot.mzlimits_callback)
            key.return_value = False
            self.right_click(second.view.plot1)
            second.view.plot2.figure.add_subplot()
            self.right_click(second.view.plot2)
            key.return_value = True
            second.eng.data.data2 = data.copy()
            self.right_click(second.view.plot1, double=True)
            self.assertEqual(second.on_dataprep_button.call_count, 2)
            self.assertEqual(second.eng.autointegrate.call_count, 2)
            np.testing.assert_array_equal(second.eng.data.data2[:, 1], [1, 0, 3])

    def test_callbacks_and_event_payloads_are_owned_by_the_window(self):
        plot, _ = self.make_plot()
        for name, handler in (("cursor_callback", plot.on_newxy), ("left_click_callback", plot.on_left_click)):
            handler(1, 2)
            callback = Mock()
            setattr(plot, name, callback)
            handler(1, 2)
            callback.assert_called_once_with(1, 2)

        scans, mz, swoop = Mock(), Mock(), Mock()
        plot.Bind(plot.EVT_SCANS_SELECTED, scans)
        plot.Bind(plot.EVT_MZLIMITS, mz)
        plot.Bind(plot.EVT_SWOOP_DRAG, swoop)
        plot.on_scans_selected(3, 6)
        event = scans.call_args.args[0]
        self.assertEqual((event.smin, event.smax, event.GetId()), (3, 6, plot.GetId()))
        plot.on_right_click()
        self.assertIsNone(scans.call_args.args[0].smin)
        plot.on_swoop_drag([1, 2, 3, 4])
        self.assertEqual(swoop.call_args.args[0].sarray, [1, 2, 3, 4])

        plot.int = 1
        plot.on_right_click()
        plot.integrate_callback = Mock()
        plot.on_right_click()
        plot.integrate_callback.assert_called_once_with()
        plot.int, plot.smash = 0, 1
        plot.on_right_click(SimpleNamespace(dblclick=True))
        plot.smash_callback = Mock()
        plot.on_right_click(SimpleNamespace(dblclick=True))
        plot.smash_callback.assert_called_once_with()
        plot.on_right_click(SimpleNamespace(dblclick=False))
        plot.mzlimits_callback = Mock()
        plot.on_right_click(SimpleNamespace(dblclick=False))
        plot.mzlimits_callback.assert_called_once_with()
        self.assertEqual(mz.call_count, 2)
        plot.smash = 2
        plot.on_right_click()
        self.assertIsInstance(mz.call_args.args[0], self.plotting.MZLimitsEvent)

        plot._clear_callbacks_on_destroy(Mock(**{"GetEventObject.return_value": plot.canvas}))
        self.assertIsNotNone(plot.cursor_callback)
        plot.Destroy()
        self.app.Yield()
        for attr in ("cursor_callback", "left_click_callback", "smash_callback", "integrate_callback", "mzlimits_callback"):
            self.assertIsNone(getattr(plot, attr))

    def test_fixed_span_posts_scan_event_to_bound_handler(self):
        plot, axes = self.make_plot()
        axes.plot(range(5), range(5))
        selection = Mock()
        plot.Bind(plot.EVT_SCANS_SELECTED, selection)
        plot.setup_zoom([axes], "fixed_span")
        plot.zoom.press(SimpleNamespace(xdata=3, inaxes=axes, button=1))
        plot.zoom.release(SimpleNamespace(xdata=1, inaxes=axes, button=1))
        selection.assert_called_once()
        event = selection.call_args.args[0]
        self.assertEqual((event.smin, event.smax, event.GetId()), (1, 3, plot.GetId()))
