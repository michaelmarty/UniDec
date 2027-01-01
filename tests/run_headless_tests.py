"""Run the GUI-independent test suite while rejecting GUI imports."""

import importlib.abc
import importlib.util
import os
from pathlib import Path
import sys
import unittest


TEST_DIRECTORY = Path(__file__).resolve().parent
PACKAGE_DIRECTORY = TEST_DIRECTORY.parent
HEADLESS_TEST_MODULES = (
    "tests.test_bundled_native_workflows",
    "tests.test_bundled_unichrom_raw",
    "tests.test_collector_tools",
    "tests.test_command_line",
    "tests.test_documentation",
    "tests.test_doubledec",
    "tests.test_gui_agent_bridge",
    "tests.test_importer_workflows",
    "tests.test_native_build",
    "tests.test_native_small_spectra",
    "tests.test_plot2d",
    "tests.test_plot_base",
    "tests.test_test_runners",
    "tests.test_unichrom_native",
    "tests.test_window_calculations",
    "tests.test_zoom_common",
    "tests.test_batch_exports",
    "tests.test_batch_parameters",
    "tests.test_biopolymertools",
    "tests.test_bundled_cd_processing",
    "tests.test_bundled_config_compatibility",
    "tests.test_bundled_im_processing",
    "tests.test_bundled_ms_processing",
    "tests.test_cd_engine",
    "tests.test_cd_scoring",
    "tests.test_cd_session",
    "tests.test_denoiser",
    "tests.test_dev_startup",
    "tests.test_dia_ptcr",
    "tests.test_engine_analysis",
    "tests.test_engine_failures",
    "tests.test_engine_history",
    "tests.test_engine_processing",
    "tests.test_engine_state",
    "tests.test_ffttools",
    "tests.test_file_parser",
    "tests.test_fitting",
    "tests.test_hdf5_tools",
    "tests.test_ht_engine",
    "tests.test_im_session",
    "tests.test_mass_spec_builder",
    "tests.test_im_functions",
    "tests.test_im_engine_split",
    "tests.test_isodec_output_names",
    "tests.test_isotopetools",
    "tests.test_matchtools",
    "tests.test_mcp_adapter",
    "tests.test_meta_dataset_io",
    "tests.test_meta_engine",
    "tests.test_meta_peak_quantitation",
    "tests.test_meta_session",
    "tests.test_parameter_metadata",
    "tests.test_pdf_writer",
    "tests.test_run_manifest",
    "tests.test_peak_quantitation",
    "tests.test_peakstructure",
    "tests.test_plot1d",
    "tests.test_plot_colors",
    "tests.test_plotting_labels",
    "tests.test_tools_extraction",
    "tests.test_tools_file_io",
    "tests.test_tools_peaks",
    "tests.test_tools_preprocessing",
    "tests.test_smart_modes",
    "tests.test_uccd_binary",
    "tests.test_unichrom_cd_stack_shapes",
    "tests.test_unichrom_scores",
    "tests.test_unichrom_workflow",
    "tests.test_unichrom_session",
    "tests.test_unidecwrapper",
    "tests.test_unidec_data",
    "tests.test_unidec_engine_io",
    "tests.test_unidec_enginebase",
    "tests.test_unidec_session",
    "tests.test_unidecstructure",
    "tests.test_unifit",
    "tests.test_waters_data_importer",
    "tests.test_native_config",
)
BLOCKED_GUI_MODULES = (
    "wx",
    "unidec.modules.gui_elements",
    "unidec.metaunidec.gui_elements",
)


def is_gui_module(module_name):
    return any(module_name == root or module_name.startswith(root + ".") for root in BLOCKED_GUI_MODULES)


class HeadlessImportGuard(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if is_gui_module(fullname):
            raise ModuleNotFoundError(
                f"Headless tests cannot import GUI dependency {fullname!r}; "
                "move GUI-independent behavior into a headless module"
            )
        return None


def install_headless_import_guard():
    original_find_spec = importlib.util.find_spec

    def headless_find_spec(name, package=None):
        if is_gui_module(name):
            return None
        return original_find_spec(name, package)

    importlib.util.find_spec = headless_find_spec
    sys.meta_path.insert(0, HeadlessImportGuard())


def main():
    if str(PACKAGE_DIRECTORY) not in sys.path:
        sys.path.insert(0, str(PACKAGE_DIRECTORY))
    install_headless_import_guard()
    modules = tuple(sys.argv[1:]) or HEADLESS_TEST_MODULES
    if not sys.argv[1:] and os.environ.get("UNIDEC_CI_NATIVE_TESTS_SEPARATE") == "1":
        from tests._test_support import NATIVE_WORKFLOW_MODULES
        separate = NATIVE_WORKFLOW_MODULES | {"test_native_config"}
        for name in modules:
            if name.rsplit(".", 1)[-1] in separate:
                print(f"Excluded {name}: runs in separate native suite", flush=True)
        modules = tuple(name for name in modules if name.rsplit(".", 1)[-1] not in separate)
    suite = unittest.defaultTestLoader.loadTestsFromNames(modules)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    raise SystemExit(0 if result.wasSuccessful() else 1)


if __name__ == "__main__":
    main()
