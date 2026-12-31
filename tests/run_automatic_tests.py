"""Run package tests while excluding tests that target research scripts."""

import ast
import os
from pathlib import Path
import signal
import subprocess
import sys
import unittest


TEST_DIRECTORY = Path(__file__).resolve().parent
PACKAGE_DIRECTORY = TEST_DIRECTORY.parent
SCRIPT_ROOTS = {"Scripts", "PublicScripts"}
# Explicit GUI inventory: adding a package test requires choosing an execution group.
GUI_TEST_MODULES = (
    "test_cd_calibration_dialog", "test_data_collectors", "test_extract2d",
    "test_fft_window", "test_grid_decon", "test_gui_agent_bridge_live", "test_gui_launch",
    "test_gui_self_test", "test_gui_workflow_components", "test_gunidec",
    "test_im_windows", "test_import_wizards", "test_importer_gui_workflows",
    "test_isodec_controls", "test_isodec_presenter",
    "test_launcher", "test_mainwindow_base", "test_mass_defect_comparison",
    "test_mass_defect_extractor", "test_mass_defects", "test_masstools", "test_meta_menu",
    "test_metaunidec_presenter", "test_metaunidec_workflows", "test_miscwindows",
    "test_nativez", "test_parameter_panels", "test_peaklistsort", "test_peakwidthtools",
    "test_plot3d", "test_plot_animations", "test_plot_event_routes",
    "test_plotting_handlers", "test_plotting_window", "test_presenter_regressions",
    "test_score_window", "test_selection_dialogs", "test_spreadsheet",
    "test_unichrom_cd_presenter", "test_unichrom_presenter", "test_unidec_presbase",
    "test_unidec_workflows", "test_unideccd_presenter", "test_unidecim_presenter",
    "test_upp", "test_zoombox",
)
SHARED_PRESENTER_MODULES = (
    "test_gunidec", "test_unidec_presbase", "test_presenter_regressions",
    "test_isodec_presenter", "test_unideccd_presenter", "test_unidecim_presenter",
    "test_metaunidec_presenter", "test_unichrom_presenter", "test_unichrom_cd_presenter",
)

if str(PACKAGE_DIRECTORY) not in sys.path:
    sys.path.insert(0, str(PACKAGE_DIRECTORY))


def targets_script_directories(test_path):
    """Return whether a test imports or constructs a path into a script tree."""
    tree = ast.parse(test_path.read_text(encoding="utf-8"), filename=str(test_path))
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            components = node.value.replace("\\", "/").split("/")
            if SCRIPT_ROOTS.intersection(components):
                return True
        elif isinstance(node, ast.Import):
            if any(alias.name.split(".", 1)[0] in SCRIPT_ROOTS for alias in node.names):
                return True
        elif isinstance(node, ast.ImportFrom) and node.module:
            if node.module.split(".", 1)[0] in SCRIPT_ROOTS:
                return True
    return False


def package_test_paths():
    included = []
    excluded = []
    for test_path in sorted(TEST_DIRECTORY.glob("test_*.py")):
        if targets_script_directories(test_path):
            excluded.append(test_path.name)
        else:
            included.append(test_path)
    return included, excluded


def run_isolated_tests(test_paths):
    """Run most GUI modules in their own process, so a crash or hang names the module that caused it."""
    from tests.run_headless_tests import HEADLESS_TEST_MODULES

    headless = {name.rsplit(".", 1)[-1] for name in HEADLESS_TEST_MODULES}
    groups = [(["tests/run_headless_tests.py"], [p for p in test_paths if p.stem in headless], 900),
              (["-m", "unittest", "-v"],
               [p for p in test_paths if p.stem in SHARED_PRESENTER_MODULES], 900)]
    groups.extend((["-m", "unittest", "-v"], [p], 300) for p in test_paths
                  if p.stem not in headless and p.stem not in SHARED_PRESENTER_MODULES)
    failed = []
    env = dict(os.environ, PYTHONIOENCODING="utf-8", PYTHONFAULTHANDLER="1")
    for command, paths, timeout in groups:
        if not paths:
            continue
        names = [f"tests.{p.stem}" for p in paths]
        print(f"Running {', '.join(names)}", flush=True)
        process = subprocess.Popen([sys.executable, *command, *names],
                                   cwd=PACKAGE_DIRECTORY, env=env, start_new_session=True)
        try:
            returncode = process.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            if sys.platform == "win32":
                subprocess.run(["taskkill", "/PID", str(process.pid), "/T", "/F"],
                               capture_output=True, check=False, timeout=30)
            else:
                os.killpg(process.pid, signal.SIGKILL)
            process.wait(timeout=30)
            failed.extend(p.name for p in paths)
            print(f"Timed out after {timeout} s: {', '.join(names)}", flush=True)
            continue
        if returncode:
            failed.extend(p.name for p in paths)
            print(f"Group exited with status {returncode}: {', '.join(names)}", flush=True)
    if failed:
        print(f"Failed test groups contain: {', '.join(failed)}", flush=True)
    else:
        print(f"All {len(test_paths)} test modules passed", flush=True)
    return not failed


def run_shared_tests(test_paths):
    loader = unittest.TestLoader()
    suite = unittest.TestSuite()
    for test_path in test_paths:
        suite.addTests(loader.discover(
            start_dir=str(TEST_DIRECTORY),
            pattern=test_path.name,
            top_level_dir=str(TEST_DIRECTORY),
        ))
    return unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful()


def main():
    # Piped output on Windows defaults to cp1252, which cannot encode the peak text markers.
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8")
    test_paths, excluded = package_test_paths()
    print(f"Excluded {len(excluded)} test modules that target Scripts/** or PublicScripts/**", flush=True)
    for name in excluded:
        print(f"Excluded {name}: targets Scripts/** or PublicScripts/**", flush=True)
    if os.environ.get("UNIDEC_CI_NATIVE_TESTS_SEPARATE") == "1":
        from tests._test_support import NATIVE_WORKFLOW_MODULES
        for path in test_paths:
            if path.stem in NATIVE_WORKFLOW_MODULES:
                print(f"Excluded {path.name}: runs in separate native suite", flush=True)
        test_paths = [path for path in test_paths if path.stem not in NATIVE_WORKFLOW_MODULES]
    run_tests = run_isolated_tests if sys.platform in ("win32", "darwin") else run_shared_tests
    raise SystemExit(0 if run_tests(test_paths) else 1)


if __name__ == "__main__":
    main()
