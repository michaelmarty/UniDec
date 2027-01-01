"""Test launcher routing, window buttons, and GUI test progress."""

from importlib.util import find_spec
import os
import runpy
import subprocess
import sys
import unittest
from unittest.mock import Mock, call, patch

from tests._test_support import has_gui_display
from unidec._version import __version__


HAS_WX = find_spec("wx") is not None


@unittest.skipUnless(HAS_WX, "wxPython is not installed")
class TestLauncherRouting(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from unidec import Launcher

        cls.launcher = Launcher

    def test_flag_aliases_positional_file_and_default_route(self):
        cases = (
            (("--meta", "-m"), "button4"),
            (("--chrom", "-c"), "button8"),
            (("--unidec", "-u"), "button1"),
            (("--im", "-i"), "button5"),
            (("--ucd", "-d"), "button9"),
            (("sample.mzML",), "button8"),
            (("",), None),
        )
        for aliases, button in cases:
            for arg in aliases:
                with self.subTest(arg=arg), patch.object(self.launcher, "Lview") as view, \
                        patch.object(sys, "argv", ["launcher"] + ([arg] if arg else [])), \
                        patch.object(self.launcher.wx, "App"):
                    app = self.launcher.UniDecLauncher()
                    expected = [call.Bind(self.launcher.wx.EVT_CLOSE, app.on_close)]
                    if button:
                        expected.append(getattr(call, button)())
                    self.assertEqual(view.return_value.mock_calls, expected)

    def test_import_keeps_the_text_encoding(self):
        code = ("import locale; locale.setlocale(locale.LC_CTYPE, ''); before = locale.getpreferredencoding(False); "
                "import unidec.Launcher; assert locale.getpreferredencoding(False) == before")
        subprocess.run([sys.executable, "-c", code], check=True, timeout=120,
                       env={**os.environ, "LC_ALL": "en_US.UTF-8" if sys.platform == "darwin" else "C.UTF-8"})

    def test_run_launcher_starts_presenter_or_passes_self_test_arguments(self):
        from unidec import gui_self_test

        with patch.object(self.launcher, "UniDecLauncher") as presenter, patch.object(gui_self_test, "main") as smoke:
            with patch.object(sys, "argv", ["launcher", "--im"]):
                self.launcher.run_launcher()
            presenter.assert_called_once_with(["--im"])
            presenter.return_value.start.assert_called_once_with()
            for flag in ("--gui-self-test", "--gui-self-test-worker"):
                with patch.object(sys, "argv", ["launcher", flag, "report"]):
                    self.assertIs(self.launcher.run_launcher(), smoke.return_value)
                smoke.assert_called_with([flag, "report"])
            presenter.assert_called_once()

    def test_script_entry_uses_self_test_result_as_exit_status(self):
        from unidec import gui_self_test

        with patch.object(sys, "argv", ["launcher", "--gui-self-test"]), \
                patch.object(sys, "path", sys.path.copy()), patch.object(gui_self_test, "main", return_value=7) as smoke:
            with self.assertRaises(SystemExit) as exit_status:
                runpy.run_path(self.launcher.__file__, run_name="__main__")
        self.assertEqual(exit_status.exception.code, 7)
        smoke.assert_called_once_with(["--gui-self-test"])


@unittest.skipUnless(HAS_WX and has_gui_display(), "wxPython requires a graphical display")
class TestLauncherWindow(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import wx
        from unidec import Launcher

        cls.wx = wx
        cls.launcher = Launcher
        cls.app = wx.GetApp()
        if cls.app is None:
            cls.app = wx.App(False)
            cls.addClassCleanup(cls.app.Destroy)

    def make_view(self, presenter=None):
        view = self.launcher.Lview(Mock() if presenter is None else presenter)
        self.addCleanup(self.app.Yield)
        self.addCleanup(self.destroy, view)
        return view

    @staticmethod
    def destroy(view):
        if view:
            view.Destroy()

    def test_application_buttons_start_the_selected_presenter(self):
        view = self.make_view()
        for number, target, start in (
            (1, "unidec.GUniDec.UniDecApp", True),
            (4, "unidec.MetaUniDec.UniDecApp", True),
            (5, "unidec.UniDecIM.UniDecIMApp", True),
            (8, "unidec.UniChrom.ChromApp", True),
            (9, "unidec.UniDecCD.UniDecCDApp", True),
            (10, "unidec.UPP.UPPApp", False),
            (11, "unidec.UniChromCD.UniChromCDApp", True),
            (12, "unidec.IsoDecGUI.IsoDecPres", True),
        ):
            with self.subTest(button=number), patch(target) as create:
                getattr(view, f"button{number}")()
                create.assert_called_once_with()
                self.assertEqual(create.return_value.start.call_count, int(start))

    def test_auxiliary_buttons_launch_wizards_and_collectors(self):
        module = self.launcher
        view = self.make_view()
        for number, target, tail, show in (
            (2, "unidec.DataCollector.DataCollector", ("Collect Data",), False),
            (3, "unidec.ImportWizard.ImportWizard", ("converter-dir",), True),
            (6, "unidec.metaunidec.meta_import_wizard.meta_import_wizard.ImportWizard", (), True),
            (7, "unidec.metaunidec.ultrameta.DataCollector", ("UltraMeta Data Collector",), False),
        ):
            with (
                self.subTest(button=number),
                patch.object(module.wx, "App") as app,
                patch("unidec.modules.unidecstructure.UniDecConfig") as config,
                patch(target) as create,
            ):
                config.return_value.UniDecDir = "converter-dir"
                getattr(view, f"button{number}")()
                app.assert_called_once_with(False)
                create.assert_called_once_with(None, *tail)
                self.assertEqual(create.return_value.Show.call_count, int(show))
                app.return_value.MainLoop.assert_called_once_with()
                self.assertEqual(config.return_value.initialize_system_paths.call_count, int(number == 3))

    def test_clicks_made_while_an_app_loads_are_discarded(self):
        view = self.make_view()
        buttons = [child for child in view.GetChildren()[0].GetChildren() if isinstance(child, self.wx.Button)]
        self.assertEqual(len(buttons), 12)

        def click():
            for button in buttons:
                self.wx.PostEvent(button, self.wx.CommandEvent(self.wx.wxEVT_BUTTON, button.GetId()))

        with patch.object(view, "loading_app", wraps=view.loading_app) as opened:
            with view.loading_app():
                self.assertTrue(self.wx.IsBusy())
                click()
            with self.assertRaisesRegex(ImportError, "missing"), view.loading_app():
                click()
                raise ImportError("missing library")
            self.app.Yield()
            self.assertEqual(opened.call_count, 2)  # Only the two calls above.
        self.assertFalse(self.wx.IsBusy())

        with patch("unidec.UPP.UPPApp") as create:  # The buttons work again.
            button = next(button for button in buttons if "Pipeline" in button.GetLabel())
            self.wx.PostEvent(button, self.wx.CommandEvent(self.wx.wxEVT_BUTTON, button.GetId()))
            self.app.Yield()
        create.assert_called_once_with()

    def test_icon_failure_keeps_window_usable_and_exit_cancels_tests(self):
        presenter = self.launcher.UniDecLauncher.__new__(self.launcher.UniDecLauncher)
        presenter.wx_app = Mock()
        with patch.object(self.launcher.os.path, "isfile", return_value=True), \
                patch.object(self.wx, "Icon", side_effect=RuntimeError("unreadable icon")):
            view = self.make_view(presenter)
        self.assertIsNone(view.icon_path)
        presenter.view = view
        view.test_cancel_event = Mock()
        with self.assertRaises(SystemExit):
            view.on_exit()
        view.test_cancel_event.set.assert_called_once_with()
        presenter.wx_app.ExitMainLoop.assert_called_once_with()
        self.app.Yield()
        presenter.view = Mock(test_cancel_event=None)
        with self.assertRaises(SystemExit):
            presenter.on_close()
        presenter.view.Destroy.assert_called_once_with()

    def test_about_displays_version_when_icon_is_absent(self):
        with patch.object(self.launcher.os.path, "isfile", return_value=False):
            view = self.make_view()
        self.assertIsNone(view.icon_path)
        with patch.object(self.wx, "MessageBox") as message:
            view.on_about()
        message.assert_called_once_with(
            f"UniDec Launcher\nVersion {__version__}", "About UniDec",
            self.wx.OK | self.wx.ICON_INFORMATION, view,
        )

    def test_progress_runs_once_reports_results_and_cancels_from_timer(self):
        from unidec import gui_self_test

        view = self.make_view()
        view._on_test_timer()
        summary = dict.fromkeys(("pass", "skip", "failure", "timeout", "cancelled"), 0)
        summary["pass"] = 1
        report = {"summary": summary, "report_path": "report.json", "success": True}

        def controller(callback, cancel_event):
            self.assertIs(cancel_event, view.test_cancel_event)
            callback(1, {"label": "UniDec", "status": "pass"})
            return report

        with (
            patch.object(gui_self_test, "run_controller", side_effect=controller) as run_controller,
            patch.object(self.wx, "ProgressDialog") as dialog,
            patch.object(self.wx, "MessageBox") as message,
            patch.object(self.launcher.threading, "Thread") as thread,
            patch.object(self.wx, "CallAfter", side_effect=lambda callback, *args: callback(*args)),
        ):
            thread.return_value.is_alive.return_value = True
            view.on_run_tests()
            view.on_run_tests()
            thread.assert_called_once()
            self.assertFalse(view.run_tests_item.IsEnabled())
            dialog.return_value.Update.side_effect = [(True, False), (False, False), (False, False)]
            view._on_test_timer()
            self.assertFalse(view.test_cancel_event.is_set())
            view._on_test_timer()
            self.assertTrue(view.test_cancel_event.is_set())
            self.assertEqual(view.test_message, "Cancelling current test")
            cancel = view.test_cancel_event
            view.test_cancel_event = None
            view._on_test_timer()
            view.test_cancel_event = cancel
            thread.call_args.kwargs["target"]()
            self.assertEqual((view.test_completed, view.test_message), (1, "UniDec: pass"))
            self.assertTrue(view.run_tests_item.IsEnabled())
            self.assertIsNone(view.test_timer)
            self.assertIsNone(view.test_thread)
            self.assertIn("Report: report.json", message.call_args.args[0])
            self.assertEqual(message.call_args.args[2], self.wx.OK | self.wx.ICON_INFORMATION)
            report["success"] = False
            view._finish_tests(report, None)
            self.assertEqual(message.call_args.args[2], self.wx.OK | self.wx.ICON_ERROR)
            run_controller.side_effect = RuntimeError("worker error")
            view.on_run_tests()
            thread.call_args.kwargs["target"]()
            self.assertTrue(view.run_tests_item.IsEnabled())
            self.assertIsNone(view.test_dialog)
            self.assertIn("worker error", message.call_args.args[0])

    def test_launcher_restores_run_tests_menu_after_controller_error(self):
        from unidec import gui_self_test
        from unidec.Launcher import UniDecLauncher

        wx = self.wx
        with patch.object(wx, "App", return_value=self.app), patch.object(sys, "argv", ["launcher"]):
            app = UniDecLauncher(ignore_args=True)
        view = app.view
        try:
            with (
                patch.object(gui_self_test, "run_controller", side_effect=RuntimeError("worker failed")),
                patch.object(wx, "ProgressDialog") as progress,
                patch.object(wx, "MessageBox") as message_box,
            ):
                event = wx.CommandEvent(wx.EVT_MENU.typeId, view.run_tests_item.GetId())
                assert view.GetEventHandler().ProcessEvent(event)
                assert not view.run_tests_item.IsEnabled()
                thread = view.test_thread
                thread.join(timeout=5)
                assert not thread.is_alive()
                app.wx_app.Yield()

                assert view.run_tests_item.IsEnabled()
                assert view.test_timer is None
                assert view.test_dialog is None
                assert view.test_thread is None
                progress.return_value.Destroy.assert_called_once_with()
                message_box.assert_called_once_with(
                    "Unable to run GUI tests:\nworker failed", "UniDec GUI Tests", wx.OK | wx.ICON_ERROR, view
                )
        finally:
            view.Destroy()

    def test_controller_error_check_ignores_test_runner_arguments(self):
        with patch.object(sys, "argv", ["unittest", "-v", "tests.test_launcher"]), \
                patch.object(self.launcher.Lview, "button8", side_effect=AssertionError("Opened UniChrom")):
            self.test_launcher_restores_run_tests_menu_after_controller_error()
