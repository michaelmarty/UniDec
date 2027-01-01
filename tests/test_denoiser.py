"""Tests for the optional UniDecPrep backend and its data-processing fallback."""

import ctypes
import os
from pathlib import Path
import platform
import runpy
import tempfile
import unittest
from unittest import mock

import numpy as np

from unidec.modules import denoiser
from unidec.modules.unidecstructure import UniDecConfig
import unidec.tools as ud


class TestDenoiserUnavailable(unittest.TestCase):
    def setUp(self):
        self.folder = tempfile.TemporaryDirectory()
        patcher = mock.patch.dict(os.environ, {"UNIDEC_PREP_DIR": self.folder.name})
        patcher.start()
        self.addCleanup(patcher.stop)
        self.addCleanup(self.folder.cleanup)

    def test_not_available(self):
        self.assertFalse(denoiser.available())
        with self.assertRaises(denoiser.DenoiserUnavailable):
            denoiser.denoise(np.array([[1000.0, 1.0], [1001.0, 2.0]]))


class TestDenoiserBackend(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        root = Path(folder.name)
        self.library = root / denoiser.LIBRARY_NAME
        self.weights = root / denoiser.WEIGHTS_NAME
        self.library.touch()
        self.weights.touch()
        self.native = mock.Mock()
        self.native.udpdn_load.return_value = 100
        for patcher in (mock.patch.dict(os.environ, {"UNIDEC_PREP_DIR": str(root)}),
                        mock.patch.object(denoiser, "_lib", None), mock.patch.object(denoiser, "_models", {}),
                        mock.patch.object(denoiser.ctypes, "CDLL", return_value=self.native)):
            patcher.start()
            self.addCleanup(patcher.stop)

    def test_library_filenames_and_unconfigured_paths(self):
        for system, expected in (("Windows", "udpdn.dll"), ("Darwin", "libudpdn.dylib"),
                                 ("Linux", "libudpdn.so")):
            with self.subTest(system=system), mock.patch.object(platform, "system", return_value=system):
                namespace = runpy.run_path(denoiser.__file__)
                self.assertEqual(namespace["LIBRARY_NAME"], expected)
        with mock.patch.dict(os.environ, {"UNIDEC_PREP_DIR": ""}):
            self.assertEqual(denoiser.library_path(), "")
            self.assertEqual(denoiser.weights_path(), "")
            self.assertFalse(denoiser.available())
            with self.assertRaisesRegex(denoiser.DenoiserUnavailable, "library not found"):
                denoiser._load_library()

    def test_availability_checks_both_files_and_explicit_weights(self):
        self.assertTrue(denoiser.available())
        self.assertEqual(denoiser.library_path(), str(self.library))
        self.weights.unlink()
        self.assertFalse(denoiser.available())
        with self.assertRaisesRegex(denoiser.DenoiserUnavailable, "weights not found"):
            denoiser.model_info("name")
        other_weights = self.weights.with_name("other.udpdn")
        other_weights.touch()
        self.assertTrue(denoiser.available(other_weights))
        with mock.patch.object(denoiser, "weights_path", return_value=""):
            self.assertFalse(denoiser.available())
            with self.assertRaisesRegex(denoiser.DenoiserUnavailable, denoiser.WEIGHTS_NAME):
                denoiser.model_info("name")
        self.library.unlink()
        self.assertFalse(denoiser.available(other_weights))
        with self.assertRaisesRegex(denoiser.DenoiserUnavailable, "library not found"):
            denoiser.model_info("name", weights=other_weights)

    def test_caches_native_library_and_models_by_resolved_path(self):
        self.native.udpdn_info.side_effect = [b"reference", None, b"alternate"]
        self.native.udpdn_load.side_effect = [100, 101]
        other = self.weights.with_name("other.udpdn")
        other.touch()
        self.assertEqual(denoiser.model_info("name"), "reference")
        self.assertIsNone(denoiser.model_info("missing", weights=self.weights))
        self.assertEqual(denoiser.model_info("name", weights=other), "alternate")
        denoiser.ctypes.CDLL.assert_called_once_with(str(self.library))
        self.assertEqual([item.args[0] for item in self.native.udpdn_load.call_args_list],
                         [os.fsencode(self.weights), os.fsencode(other)])
        self.assertEqual(self.native.udpdn_info.call_args_list,
                         [mock.call(100, b"name"), mock.call(100, b"missing"), mock.call(101, b"name")])
        self.assertIs(self.native.udpdn_denoise.restype, ctypes.c_int)
        self.assertIs(self.native.udpdn_load.restype, ctypes.c_void_p)

    def test_failed_model_initialization_reports_native_message_and_can_retry(self):
        def fail_then_load(path, diagnostic, size):
            if self.native.udpdn_load.call_count == 1:
                diagnostic.value = b"invalid weights"
                return None
            return 100

        self.native.udpdn_load.side_effect = fail_then_load
        self.native.udpdn_info.return_value = b"ready"
        with self.assertRaisesRegex(RuntimeError, "invalid weights"):
            denoiser.model_info("name")
        self.assertEqual(denoiser.model_info("name"), "ready")
        self.assertEqual(self.native.udpdn_load.call_count, 2)

    def test_sanitizes_spectrum_and_passes_gate_flag_to_native_backend(self):
        data = np.array([[200, 3, 1], [100, 2, 2], [200, -5, 3], [np.nan, 10, 4],
                         [0, 10, 5], [100, 4, 6], [300, np.inf, 7], [400, -1, 8]])
        before = data.copy()
        for gate in (True, False):
            with self.subTest(gate=gate):
                def denoise(model, mz_ptr, input_ptr, size, output_ptr, flags, alpha):
                    self.assertEqual((model, flags), (100, 0 if gate else 1))
                    array = ctypes.c_double * size
                    mz = np.ctypeslib.as_array(array.from_address(mz_ptr))
                    intensity = np.ctypeslib.as_array(array.from_address(input_ptr))
                    out = np.ctypeslib.as_array(array.from_address(output_ptr))
                    np.testing.assert_array_equal(mz, [100, 200, 400])
                    np.testing.assert_array_equal(intensity, [6, 3, 0])
                    alpha._obj.value = 0 if gate else 1
                    out[:] = intensity if gate else intensity / 2
                    return 0

                self.native.udpdn_denoise.side_effect = denoise
                with mock.patch("builtins.print") as output:
                    result = denoiser.denoise(data, gate=gate)
                self.assertEqual(output.called, gate)
                np.testing.assert_array_equal(result, [[100, 6 if gate else 3], [200, 3 if gate else 1.5], [400, 0]])
        np.testing.assert_array_equal(data, before)

    def test_rejects_bad_shapes_and_skips_empty_valid_data(self):
        for data in ([1, 2], [[1], [2]]):
            with self.assertRaisesRegex(ValueError, "N x 2"):
                denoiser.denoise(data)
        self.assertEqual(denoiser.denoise([[0, 3], [np.inf, 4]]).shape, (0, 2))
        self.native.udpdn_load.assert_not_called()

    def test_native_errors_preserve_known_and_unknown_codes(self):
        for code, message in ((4, "bad input"), (17, "error 17")):
            with self.subTest(code=code):
                self.native.udpdn_denoise.return_value = code
                with self.assertRaisesRegex(RuntimeError, message):
                    denoiser.denoise([[100, 1], [101, 2]])


if __name__ == "__main__":
    unittest.main()
