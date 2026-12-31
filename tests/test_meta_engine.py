import builtins
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import runpy
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, call, patch

import h5py
import numpy as np
from pyimzml.ImzMLParser import ImzMLParser
from pyimzml.ImzMLWriter import ImzMLWriter

from unidec.metaunidec import mudeng
from unidec.metaunidec.imzml_reader import hdf5_to_imzml
from unidec.modules.hdf5_tools import replace_dataset

from tests._test_support import (
    configure_synthetic_triangle, require_native, synthetic_triangle, write_synthetic_mzml,
)


class TestSyntheticCollectionWorkflow(unittest.TestCase):
    def test_meta_and_unichrom_open_process_deconvolve_and_export(self):
        from unidec.modules.ChromEng import ChromEngine

        for engine_type in (mudeng.MetaUniDec, ChromEngine):
            with self.subTest(engine=engine_type.__name__), tempfile.TemporaryDirectory() as directory:
                engine = engine_type()
                require_native(Path(engine.config.UniDecPath).is_file(), "Requires native UniDec")
                path = Path(directory, "synthetic_collection.hdf5")
                first, second = synthetic_triangle(), synthetic_triangle()
                second[:, 1] *= 2
                if engine_type is ChromEngine:
                    mzml = path.with_suffix(".mzML")
                    write_synthetic_mzml(mzml, (first, second))
                    engine.open_chrom(str(mzml))
                    try:
                        for scan in (1, 2):
                            engine.get_data_from_scans([scan, scan])
                            engine.add_manual_selection()
                        engine.reset_vars()
                    finally:
                        engine.chromdat.close()
                    np.testing.assert_allclose(engine.ticdat, [[1, 3], [2, 6]], atol=1e-6, rtol=0)
                else:
                    engine.data.new_file(str(path))
                    for index, data in enumerate((first, second), start=1):
                        engine.data.add_data(data, name=f"scan {index}", export=False)
                    engine.data.export_hdf5()
                    engine.open(str(path))
                configure_synthetic_triangle(engine)
                engine.config.exnorm = 0
                engine.config.exchoice = 0  # Peak height, in original intensity units.

                engine.process_data()
                self.assertEqual(engine.out, 0)
                engine.run_unidec()
                self.assertEqual(engine.out, 0)
                engine.pick_peaks()
                engine.export_params()

                self.assertEqual(len(engine.data.spectra), 2)
                self.assertEqual(engine.pks.masses.tolist(), [1000])
                for scan, area in zip(engine.data.spectra, (6, 12)):
                    self.assertAlmostEqual(np.trapezoid(scan.massdat[:, 1], scan.massdat[:, 0]), area, delta=0.002)
                exports = np.loadtxt(engine.config.output_file("extracts.txt"), ndmin=2)
                self.assertEqual(exports.shape, (2, 3))
                np.testing.assert_allclose(exports[1], [1000, 1, 2], atol=0.002, rtol=0)
                peaks = np.loadtxt(engine.config.output_file("peaks.txt"), delimiter=",", usecols=(0, 1), ndmin=2)
                np.testing.assert_allclose(peaks, [[1000, 2]], atol=0.002, rtol=0)


class TestMetaUniDecImaging(unittest.TestCase):
    def test_missing_imaging_dependency_allows_engine_import(self):
        original_import = builtins.__import__

        def import_without_imaging(name, *args, **kwargs):
            if name == "pyimzml.ImzMLWriter":
                raise ImportError("pyimzML unavailable")
            return original_import(name, *args, **kwargs)

        output = StringIO()
        with patch.object(builtins, "__import__", side_effect=import_without_imaging), redirect_stdout(output):
            namespace = runpy.run_path(mudeng.__file__)
        self.assertIn("Imaging features won't work", output.getvalue())
        self.assertEqual(namespace["MetaUniDec"]().config.agent_mode, "metaunidec")

    def test_imzml_export_keeps_pixel_without_mass_data(self):
        with tempfile.TemporaryDirectory() as directory:
            project = str(Path(directory, "pixels.hdf5"))
            coords = (6, 9, 2)
            with h5py.File(project, "w") as hdf:
                config = hdf.create_group("config")
                config.attrs["masslb"] = 150
                config.attrs["massub"] = 250
                dataset = hdf.create_group("ms_dataset")
                dataset.attrs["num"] = 1
                scan = dataset.create_group("0")
                scan["raw_data"] = [[100, 4], [101, 8]]
                for axis, value in zip(("xpos", "ypos", "zpos"), coords):
                    scan.attrs[axis] = value

            engine = mudeng.MetaUniDec()
            engine.open(project)
            self.assertEqual(engine.data.spectra[0].massdat.size, 0)

            for name, export in (("engine", engine.write_to_imzML),
                                 ("project", lambda path: hdf5_to_imzml(project, path))):
                with self.subTest(export=name):
                    exported = str(Path(directory, name + ".imzML"))
                    export(exported)
                    with ImzMLParser(exported) as parser:
                        self.assertEqual(parser.coordinates, [coords])
                        masses, intensities = parser.getspectrum(0)
                        np.testing.assert_array_equal(masses, [150, 250])
                        np.testing.assert_array_equal(intensities, [0, 0])

    def test_imzml_project_preserves_pixels_and_exports_deconvolved_spectra(self):
        coordinates = [(8, 2, 1), (3, 7, 1)]
        spectra = [np.array([[100, 2], [101, 9]]), np.array([[100, 4], [102, 5]])]
        with tempfile.TemporaryDirectory() as directory:
            imzml = str(Path(directory, "pixels.imzML"))
            project = str(Path(directory, "pixels.hdf5"))
            exported = str(Path(directory, "deconvolved.imzML"))
            with ImzMLWriter(imzml) as writer:
                for coords, spectrum in zip(coordinates, spectra):
                    writer.addSpectrum(spectrum[:, 0], spectrum[:, 1], coords)

            engine = mudeng.MetaUniDec()
            engine.imzml_to_hdf5(imzml, project)
            with h5py.File(project, "r+") as hdf:
                dataset = hdf["ms_dataset"]
                self.assertEqual(dataset.attrs["num"], 2)
                self.assertEqual((dataset.attrs["v1name"], dataset.attrs["v2name"]), ("xpos", "ypos"))
                for index, (coords, spectrum) in enumerate(zip(coordinates, spectra)):
                    scan = dataset[str(index)]
                    self.assertEqual(tuple(scan.attrs[k] for k in ("xpos", "ypos", "zpos")), coords)
                    np.testing.assert_array_equal(scan["raw_data"], spectrum)

                # Stand in for the native engine's saved grids and extracts.
                mass_axis = [199, 200, 201]
                mass_grid = np.array([[0, 9, 0], [0, 5, 0]])
                mz_grid = np.array([[2, 9, 0], [4, 0, 5]])
                for index, intensities in enumerate(mass_grid):
                    dataset[str(index)]["mass_data"] = np.column_stack((mass_axis, intensities))
                for prefix, axis, grid in (("mass", mass_axis, mass_grid),
                                           ("mz", [100, 101, 102], mz_grid)):
                    dataset[f"{prefix}_axis"] = axis
                    dataset[f"{prefix}_sum"] = grid.sum(axis=0)
                    dataset[f"{prefix}_grid"] = grid.ravel()
                peaks = hdf.create_group("peaks")
                peaks["peakdata"] = [[200, 14]]
                peaks["extracts"] = [[9], [5]]

            engine.open(project)
            self.assertEqual((engine.data.v1name, engine.data.v2name), ("xpos", "ypos"))
            for spectrum, expected in zip(engine.data.spectra, spectra):
                np.testing.assert_array_equal(spectrum.rawdata, expected)
            with patch.object(mudeng, "metaunidec_call") as native:
                engine.pick_peaks(refresh=False)
            native.assert_not_called()
            np.testing.assert_array_equal(engine.generate_image(), [[8, 2, 9], [3, 7, 5]])

            engine.write_to_imzML(exported)
            with ImzMLParser(exported) as parser:
                self.assertEqual(parser.coordinates, coordinates)
                for index, intensities in enumerate(mass_grid):
                    masses, values = parser.getspectrum(index)
                    np.testing.assert_array_equal(masses, mass_axis)
                    np.testing.assert_array_equal(values, intensities)

    def test_imzml_reimport_replaces_old_pixels_and_preserves_configuration(self):
        with tempfile.TemporaryDirectory() as directory:
            imzml = str(Path(directory, "replacement.imzML"))
            project = str(Path(directory, "pixels.hdf5"))
            with ImzMLWriter(imzml) as writer:
                writer.addSpectrum([100, 101], [4, 8], (6, 9, 1))
            with h5py.File(project, "w") as hdf:
                dataset = hdf.create_group("ms_dataset")
                dataset.attrs["num"] = 2
                for index in range(2):
                    dataset.create_group(str(index))["raw_data"] = [[99, 3]]
                hdf.create_group("config").attrs["massbins"] = 7.5

            engine = mudeng.MetaUniDec()
            engine.imzml_to_hdf5(imzml, project)

            with h5py.File(project, "r") as hdf:
                self.assertEqual(hdf["config"].attrs["massbins"], 7.5)
                dataset = hdf["ms_dataset"]
                self.assertEqual(dataset.attrs["num"], 1)
                self.assertEqual(list(dataset), ["0"])
                self.assertEqual(dataset["0"].attrs["Position"], "6,9,1")
                np.testing.assert_array_equal(dataset["0/raw_data"], [[100, 4], [101, 8]])


class TestMetaUniDecFullOutputs(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = str(Path(directory.name, "collection.hdf5"))
        self.engine = mudeng.MetaUniDec()
        self.engine.setup_filenames(self.path)
        self.engine.data.new_file(self.path)
        self.engine.data.add_data(np.array([[100, 2], [101, 4]]), name="first")
        self.engine.data.add_data(np.array([[200, 3], [201, 6]]), name="second")
        self.engine.config.datanorm = 0
        self.engine.config.meta_fast = 1
        self.engine.config.write_hdf5()

    def _saved_fast_mode(self):
        with h5py.File(self.path, "r") as hdf:
            return hdf["config"].attrs["meta_fast"]

    def test_complete_charge_resolved_outputs_skip_rebuild(self):
        for spectrum in self.engine.data.spectra:
            spectrum.mzgrid = np.array([2, 4])
            spectrum.massgrid = np.array([3, 6])
            spectrum.zdata = np.array([[2, 6]])

        with patch.object(mudeng, "metaunidec_call") as native, \
                patch.object(self.engine.config, "write_hdf5") as save, \
                patch.object(self.engine.data, "import_hdf5") as reload, \
                patch.object(self.engine, "update_history") as history:
            self.assertEqual(self.engine.ensure_full_outputs(), 0)

        native.assert_not_called()
        save.assert_not_called()
        reload.assert_not_called()
        history.assert_not_called()
        self.assertEqual(self._saved_fast_mode(), 1)

    def test_rebuild_reloads_outputs_and_restores_saved_fast_mode(self):
        first, second = self.engine.data.spectra
        first.mzgrid = second.mzgrid = np.array([1, 2])
        first.massgrid = np.array([2, 4])
        first.zdata = second.zdata = np.array([[2, 3]])

        def rebuild(config, flag):
            self.assertEqual(config.meta_fast, 0)
            self.assertEqual(self._saved_fast_mode(), 0)
            with h5py.File(self.path, "a") as hdf:
                for index, scale in enumerate((1, 2)):
                    scan = hdf[f"ms_dataset/{index}"]
                    replace_dataset(scan, "mz_grid", np.array([2, 4]) * scale)
                    replace_dataset(scan, "mass_grid", np.array([3, 6]) * scale)
                    replace_dataset(scan, "charge_data", np.array([[2, 6 * scale]]))
            return 0

        def record_history():
            self.assertEqual(self.engine.config.meta_fast, 1)
            self.assertEqual(self._saved_fast_mode(), 1)
            np.testing.assert_array_equal(second.massgrid, [6, 12])

        with patch.object(mudeng, "metaunidec_call", side_effect=rebuild) as native, \
                patch.object(self.engine, "update_history", side_effect=record_history) as history:
            self.assertEqual(self.engine.ensure_full_outputs(), 0)

        native.assert_called_once_with(self.engine.config, "-decon")
        history.assert_called_once_with()
        np.testing.assert_array_equal(first.mzgrid, [2, 4])
        np.testing.assert_array_equal(second.zdata, [[2, 12]])

    def test_failed_rebuild_restores_fast_mode_without_reloading_or_updating_history(self):
        for outcome in (7, RuntimeError("rebuild failed")):
            with self.subTest(outcome=outcome):
                def rebuild(config, flag):
                    self.assertEqual(config.meta_fast, 0)
                    self.assertEqual(self._saved_fast_mode(), 0)
                    if isinstance(outcome, Exception):
                        raise outcome
                    return outcome

                with patch.object(mudeng, "metaunidec_call", side_effect=rebuild) as native, \
                        patch.object(self.engine.data, "import_hdf5") as reload, \
                        patch.object(self.engine, "update_history") as history:
                    if isinstance(outcome, Exception):
                        with self.assertRaisesRegex(RuntimeError, "rebuild failed"):
                            self.engine.ensure_full_outputs()
                    else:
                        self.assertEqual(self.engine.ensure_full_outputs(), outcome)

                native.assert_called_once_with(self.engine.config, "-decon")
                reload.assert_not_called()
                history.assert_not_called()
                self.assertEqual(self.engine.config.meta_fast, 1)
                self.assertEqual(self._saved_fast_mode(), 1)


class TestMetaUniDecImportRouting(unittest.TestCase):
    def setUp(self):
        self.engine = mudeng.MetaUniDec()
        parser = patch.object(mudeng, "automzml", autospec=True)
        self.parser = parser.start()
        self.addCleanup(parser.stop)
        detect_dia = patch.object(mudeng.dia_ptcr, "is_dia_ptcr", side_effect=lambda path: Path(path).suffix == ".raw")
        detect_dia.start()
        self.addCleanup(detect_dia.stop)

    def test_individual_imports_dispatch_by_bin_type_and_dia_ptcr(self):
        source_dir = Path("incoming")
        ordinary = str(source_dir / "sample.mzML")
        dia = str(source_dir / "dia.raw")
        self.parser.extract.return_value = "timed.hdf5"
        self.parser.extract_scans.return_value = "scans.hdf5"
        self.parser.extract_dia_ptcr.return_value = "dia.hdf5"

        self.engine.import_mzml([ordinary], timestep="2.5")
        self.assertEqual(self.engine.outpath, "timed.hdf5")
        self.engine.import_mzml([ordinary], scanstep=4)
        self.assertEqual(self.engine.outpath, "scans.hdf5")
        self.engine.import_mzml([dia], scanstep=4)
        self.assertEqual(self.engine.outpath, "dia.hdf5")

        self.assertEqual(self.parser.mock_calls, [
            call.extract("sample.mzML", str(source_dir), 2.5, "hdf5"),
            call.extract_scans("sample.mzML", str(source_dir), 4, "hdf5"),
            call.extract_dia_ptcr(dia),
        ])

    def test_multi_file_imports_preserve_order_and_forward_time_and_scan_bounds(self):
        paths = [str(Path("second", "b.mzML")), str(Path("first", "a.mzML"))]
        self.parser.extract_timepoints.return_value = "times.hdf5"
        self.parser.extract_scans_multiple_files.return_value = "scans.hdf5"

        self.engine.import_mzml(paths, starttp=0, endtp=4.5, timestep=0.5, name="times")
        self.assertEqual(self.engine.outpath, "times.hdf5")
        self.engine.import_mzml(paths, startscan=0, endscan=15, name="scans")
        self.assertEqual(self.engine.outpath, "scans.hdf5")

        self.assertEqual(self.parser.mock_calls, [
            call.extract_timepoints(["b.mzML", "a.mzML"], ["second", "first"], 0, 4.5, 0.5, outputname="times"),
            call.extract_scans_multiple_files(["b.mzML", "a.mzML"], ["second", "first"], 0, 15, "scans"),
        ])

    def test_multi_file_import_with_dia_ptcr_requires_individual_projects(self):
        self.engine.outpath = "old.hdf5"
        output = StringIO()

        with redirect_stdout(output):
            self.engine.import_mzml(["sample.mzML", "dia.raw"], startscan=1, endscan=10)

        self.assertIsNone(self.engine.outpath)
        self.assertEqual(self.parser.mock_calls, [])
        self.assertIn("Import DIA-PTCR files as individual RAW projects", output.getvalue())

    def test_failed_individual_import_reports_the_path_and_continues(self):
        paths = [str(Path("incoming", name)) for name in ("missing.mzML", "later.mzML")]
        self.parser.extract.side_effect = [OSError("cannot open spectrum"), "later.hdf5"]
        output = StringIO()

        with redirect_stdout(output):
            self.engine.import_mzml(paths)

        self.assertEqual(self.engine.outpath, "later.hdf5")
        self.assertEqual(self.parser.mock_calls, [
            call.extract(Path(path).name, str(Path(path).parent), 1.0, "hdf5") for path in paths
        ])
        self.assertIn("cannot open spectrum", output.getvalue())
        self.assertIn(f"Errors: {[paths[0]]}", output.getvalue())


class TestMetaUniDecProjectBatch(unittest.TestCase):
    def test_config_updates_both_projects_around_an_unwritable_path(self):
        engine = mudeng.MetaUniDec()
        engine.config.massbins = 2.5
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            first, last = root / "first.hdf5", root / "last.hdf5"
            for path in (first, last):
                with h5py.File(path, "w") as hdf:
                    hdf["ms_dataset/0/raw_data"] = [[100, 4]]
                    hdf.require_group("config").attrs["massbins"] = 1.0

            engine.batch_set_config([str(first), str(root / "missing" / "bad.hdf5"), str(last)])

            for path in (first, last):
                with self.subTest(project=path.name), h5py.File(path, "r") as hdf:
                    self.assertEqual(hdf["config"].attrs["massbins"], 2.5)
                    np.testing.assert_array_equal(hdf["ms_dataset/0/raw_data"], [[100, 4]])

    def test_native_batch_targets_each_project_after_an_exception(self):
        engine = mudeng.MetaUniDec()
        paths = ["first.hdf5", "native-failure.hdf5", "bad.hdf5", "last.hdf5"]
        output = StringIO()
        with patch.object(mudeng, "metaunidec_call", side_effect=[0, 7, OSError("cannot run project"), 0]) as native, \
                redirect_stdout(output):
            self.assertEqual(engine.batch_run_unidec(paths), 2)

        self.assertEqual(native.call_args_list, [call(engine.config, "-all", path=path) for path in paths])
        self.assertIn("native-failure.hdf5: UniDec exited with code 7", output.getvalue())
        self.assertIn("cannot run project", output.getvalue())

    def test_batch_extract_only_picks_peaks_for_projects_that_open(self):
        engine = mudeng.MetaUniDec()
        paths = ["first.hdf5", "bad.hdf5", "last.hdf5"]
        operations = Mock()
        operations.open.side_effect = [None, OSError("cannot open project"), None]
        output = StringIO()
        with patch.object(engine, "open", operations.open), patch.object(engine, "pick_peaks", operations.pick_peaks), \
                redirect_stdout(output):
            engine.batch_extract(paths)

        self.assertEqual(operations.mock_calls, [
            call.open(paths[0]), call.pick_peaks(), call.open(paths[1]), call.open(paths[2]), call.pick_peaks(),
        ])
        self.assertIn("cannot open project", output.getvalue())


class TestMetaUniDecEngineOperations(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.engine = mudeng.MetaUniDec()
        self.project = str(self.root / "collection.hdf5")
        self.engine.setup_filenames(self.project)
        self.engine.data.new_file(self.project)

    def test_native_command_preserves_argument_order_and_explicit_path(self):
        config = self.engine.config
        with patch.object(mudeng.run_binary, "exe_call", return_value=7) as execute:
            status = mudeng.metaunidec_call(config, "-all", path=self.root / "other.hdf5",
                                          start="1", end="10")
        self.assertEqual(status, 7)
        execute.assert_called_once_with(
            [config.UniDecPath, str(self.root / "other.hdf5"), "-all", "-start", "1", "-end", "10"])

    def test_open_uses_current_project_and_speedy_import(self):
        with patch("unidec.metaunidec.mudeng.MetaDataSet.import_hdf5") as load:
            self.engine.open(None, speedy=True)
        load.assert_called_once_with(self.project, speedy=True)
        self.assertEqual(self.engine.config.hdf_file, self.project)
        self.assertIsNone(self.engine.find_output_file("missing.txt"))
        output = Path(self.engine.config.output_file("mass.txt"))
        output.touch()
        self.assertEqual(self.engine.find_output_file("mass.txt"), str(output))

    def test_invalid_configuration_prevents_native_execution(self):
        with patch.object(self.engine, "check_badness", return_value=1), \
                patch.object(mudeng, "metaunidec_call") as native:
            self.engine.run_unidec()
        native.assert_not_called()

    def test_exports_spectra_and_configuration(self):
        self.engine.export_spectra()
        self.engine.data.spectra = [
            SimpleNamespace(var1=0.5, rawdata=np.array([[100, 5], [200, 6]])),
            SimpleNamespace(var1=1.5, rawdata=np.array([[100, 8], [200, 9]])),
        ]
        self.engine.export_spectra()
        for spectrum in self.engine.data.spectra:
            output = self.engine.config.output_file(f"{spectrum.var1}.txt")
            np.testing.assert_array_equal(np.loadtxt(output), spectrum.rawdata)
        self.assertTrue(Path(self.engine.config.confname).is_file())

    def test_numbers_added_to_export_names_do_not_replace_another_spectrum(self):
        names = ("x", "X", "x_1", "x_2")
        self.engine.data.spectra = [SimpleNamespace(var1=name, rawdata=np.array([[100, i], [200, i]]))
                                    for i, name in enumerate(names)]
        self.engine.export_spectra()
        for i, name in enumerate(("x_3", "X_4", "x_1", "x_2")):
            np.testing.assert_array_equal(np.loadtxt(self.engine.config.output_file(name + ".txt"))[:, 1], [i, i])

    def test_spectra_with_the_same_value_export_to_separate_files(self):
        self.engine.data.spectra = [SimpleNamespace(var1=value, rawdata=np.array([[100, i], [200, i]]))
                                    for i, value in enumerate((0, 1, 0))]
        self.engine.export_spectra()
        for i, name in enumerate(("0_1", "1", "0_3")):
            np.testing.assert_array_equal(np.loadtxt(self.engine.config.output_file(name + ".txt"))[:, 1], [i, i])

    def test_failed_peak_summary_does_not_block_extract_export(self):
        self.engine.data.var1 = np.array([1, 2])
        self.engine.pks.add_peaks([[100, 10]])
        self.engine.pks.peaks[0].extracts = [3, 4]
        original_save = np.savetxt

        def save_text(path, *args, **kwargs):
            if Path(path).name == "peaks.txt":
                raise OSError("cannot write peaks")
            return original_save(path, *args, **kwargs)

        with patch.object(mudeng.np, "savetxt", side_effect=save_text):
            self.engine.export_params()
        np.testing.assert_array_equal(np.loadtxt(self.engine.config.output_file("extracts.txt")),
                                      [[0, 1, 2], [100, 3, 4]])

    def test_csv_reader_dispatches_full_names_and_corrected_paths(self):
        csv = self.root / "sequence.csv"
        other_directory = self.root / "prefilled"
        other_directory.mkdir()
        first = "x" * (len(str(other_directory)) + 1)
        # Keep the long stem as the widest CSV value, before the reader appends .raw.
        (other_directory / (first + ".raw")).touch()
        (self.root / "local.raw").touch()
        csv.write_text(f"header\nFile Name,Path,Time\n{first},{other_directory},1\nlocal,missing,2\n",
                       encoding="utf-8")
        with patch.object(mudeng.automzml, "extract_scans_multiple_files", return_value="combined.hdf5") as extract:
            self.assertEqual(self.engine.csv_reader(str(csv)), "combined.hdf5")
        files, directories = extract.call_args.args
        np.testing.assert_array_equal(files, [first + ".raw", "local.raw"])
        np.testing.assert_array_equal(directories, [str(other_directory), str(self.root)])
        arguments = extract.call_args.kwargs
        self.assertEqual((arguments["startscan"], arguments["endscan"], arguments["outputname"]),
                         (0, -1, "sequence"))
        np.testing.assert_array_equal(arguments["vars"][:, arguments["keys"]["Time"]], ["1", "2"])
        (self.root / "local.raw").unlink()
        with patch.object(mudeng.automzml, "extract_scans_multiple_files") as extract:
            self.assertIsNone(self.engine.csv_reader(str(csv)))
        extract.assert_not_called()

    def test_empty_peaks_can_be_loaded_and_exported(self):
        self.engine.data.peaks = np.empty((0, 2))
        self.engine.data.var1 = np.array([1, 2])
        with patch.object(self.engine, "sum_masses") as sum_masses:
            self.engine.pick_peaks(refresh=False)
        sum_masses.assert_called_once_with(refresh=False)
        self.assertEqual(self.engine.pks.peaks, [])
        np.testing.assert_array_equal(np.loadtxt(self.engine.config.output_file("extracts.txt")), [0, 1, 2])
