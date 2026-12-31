import io
import os
import tempfile
import unittest
import zipfile
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import Mock, call, patch

import numpy as np

from unidec import tools


class TestValueConversion(unittest.TestCase):
    def test_numeric_fields_parse_values_and_preserve_failure_sentinels(self):
        self.assertEqual(tools.string_to_value(" 1.25e2 "), 125.0)
        self.assertEqual(tools.simp_string_to_value(" 1.25e2 "), 125.0)
        self.assertEqual(tools.string_to_int(" -42 "), -42)

        for invalid in ("", "not a number", None):
            with self.subTest(invalid=invalid):
                self.assertEqual(tools.string_to_value(invalid), "")
                self.assertIs(tools.simp_string_to_value(invalid), False)
                self.assertIs(tools.string_to_int(invalid), False)
                self.assertEqual(tools.string_to_int(invalid, default=7), 7)

    def test_decimal_formatter_uses_grouped_integers_or_template_precision(self):
        self.assertEqual(tools.decimal_formatter(1234.75, 1), "1,234")
        self.assertEqual(tools.decimal_formatter(1.236, 0.01), "1.24")

    def test_isempty_handles_array_conversion_failure(self):
        class UnavailableArray:
            def __array__(self, dtype=None, copy=None):
                raise ValueError("array data is unavailable")

        with redirect_stdout(io.StringIO()) as output:
            self.assertFalse(tools.isempty(UnavailableArray()))
        self.assertIn("Error testing emptiness", output.getvalue())


class TestFileDiscovery(unittest.TestCase):
    def test_common_prefix_keeps_complete_directory_components(self):
        for system, separator in (("Windows", "\\"), ("Linux", "/")):
            with self.subTest(system=system), patch("platform.system", return_value=system):
                parent = separator.join(("data", "runs"))
                paths = [parent + separator + name for name in ("sample-one.raw", "sample-two.raw")]
                self.assertEqual(tools.commonprefix(paths), parent)

    def test_match_files_applies_a_glob_and_optional_exclusion_to_entry_names(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "sample.raw").mkdir()
            (root / "sample_fixed.raw").touch()
            (root / "notes.txt").touch()

            self.assertCountEqual(tools.match_files(root, "*.raw"), ["sample.raw", "sample_fixed.raw"])
            np.testing.assert_array_equal(tools.match_files(root, "*.raw", exclude="fixed"), ["sample.raw"])
            self.assertEqual(tools.match_files(root, "*.mzML").size, 0)

    def test_recursive_matching_distinguishes_files_and_directories(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            nested = root / "nested"
            nested.mkdir()
            raw_directory = nested / "instrument.raw"
            raw_directory.mkdir()
            raw_file = nested / "spectrum.raw"
            raw_file.touch()
            (nested / "uppercase.RAW").touch()
            (root / "notes.txt").touch()

            np.testing.assert_array_equal(tools.match_dirs_recursive(root), [str(raw_directory)])
            np.testing.assert_array_equal(tools.match_files_recursive(root), [str(raw_file)])
            np.testing.assert_array_equal(tools.match_files_recursive(root, ".RAW"),
                                          [str(nested / "uppercase.RAW")])

    def test_output_path_prefers_existing_short_name_and_falls_back_to_legacy_name(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory, "sample.v1.raw")
            output = Path(directory, "sample.v1_unidecfiles")
            output.mkdir()
            legacy = output / "sample.v1_mass.txt"
            legacy.touch()
            self.assertEqual(tools.get_unidec_output_path(source, "mass.txt"), str(legacy))

            short = output / "mass.txt"
            short.touch()
            self.assertEqual(tools.get_unidec_output_path(source, "mass.txt"), str(short))
            self.assertEqual(tools.get_unidec_output_path_from_header(str(source.with_suffix("")), "mass.txt"),
                             str(short))


class TestFileExport(unittest.TestCase):
    def test_zip_replaces_archive_with_top_level_files_and_relative_member_names(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "sample_unidecfiles"
            source.mkdir()
            (source / "input.dat").write_bytes(b"spectrum")
            (source / "mass.txt").write_bytes(b"peaks")
            (source / "nested").mkdir()
            (source / "nested" / "other.txt").touch()
            archive_path = root / "sample.zip"
            with zipfile.ZipFile(archive_path, "w") as archive:
                archive.writestr("old.dat", b"old")

            output = io.StringIO()
            for source_arg in (source, None):
                with self.subTest(directory=source_arg):
                    with patch("os.getcwd", return_value=str(source)), redirect_stdout(output):
                        tools.zip_folder(archive_path, directory=source_arg)

                    with zipfile.ZipFile(archive_path) as archive:
                        self.assertCountEqual(archive.namelist(), ["input.dat", "mass.txt"])
                        self.assertEqual(archive.read("input.dat"), b"spectrum")
                        self.assertEqual(archive.read("mass.txt"), b"peaks")
            self.assertIn(f"Zipping directory: {source}", output.getvalue())
            self.assertIn(f"File saved to: {archive_path}", output.getvalue())

    def test_text_exports_preserve_header_fixed_precision_and_default_numpy_precision(self):
        data = np.array([[1.23456789, -2.5], [0.125, 9]])
        with tempfile.TemporaryDirectory() as directory:
            fixed = Path(directory, "fixed.txt")
            default = Path(directory, "default.txt")

            tools.dataexport(data, fixed, header="mz intensity")
            tools.savetxt(default, data)

            self.assertEqual(fixed.read_text().splitlines(),
                             ["# mz intensity", "1.234568 -2.500000", "0.125000 9.000000"])
            np.testing.assert_array_equal(np.loadtxt(default), data)

    def test_binary_export_writes_native_float32_in_row_order(self):
        data = np.array([[100.25, 1.5, 4], [101.5, 2.75, -5]], dtype=np.float64).T
        expected = np.array([100.25, 101.5, 1.5, 2.75, 4, -5], dtype=np.float32)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "spectrum.bin")

            tools.dataexportbin(data, path)

            self.assertEqual(path.read_bytes(), expected.tobytes())
            self.assertEqual(data.dtype, np.float64)

    def test_export_retries_with_the_extended_windows_path(self):
        data = Mock()
        binary = data.astype.return_value
        binary.tofile.side_effect = [OSError("path too long"), None]
        filename = "spectrum.dat"
        retry_path = "\\\\?\\" + os.path.join(os.getcwd(), filename)
        output = io.StringIO()
        with redirect_stdout(output):
            with patch("numpy.savetxt", side_effect=[OSError("path too long"), None]) as writer:
                tools.dataexport(data, filename, header="test")
                self.assertEqual(writer.call_args_list, [call(filename, data, fmt="%f", header="test"),
                                                         call(retry_path, data, fmt="%f", header="test")])
            with patch("numpy.savetxt", side_effect=[OSError("path too long"), None]) as writer:
                tools.savetxt(filename, data)
                self.assertEqual(writer.call_args_list, [call(filename, data), call(retry_path, data)])
            tools.dataexportbin(data, filename)

        self.assertEqual(binary.tofile.call_args_list, [call(filename, sep=""), call(retry_path, sep="")])
        self.assertEqual(output.getvalue().count("Your path length might exceed the limit for Windows"), 3)


if __name__ == "__main__":
    unittest.main()
