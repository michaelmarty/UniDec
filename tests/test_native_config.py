"""The ctypes Config mirror in unidecwrapper matches the native struct."""

import ctypes
import unittest

from tests._test_support import require_engine


class TestNativeConfigLayout(unittest.TestCase):
    @require_engine
    def test_ctypes_config_layout_matches_native(self):
        from unidec.modules.unidecwrapper import Config, unideclib

        unideclib.ConfigSize.restype = ctypes.c_int
        self.assertEqual(ctypes.sizeof(Config), unideclib.ConfigSize())

        layout = unideclib.ConfigFieldLayout
        layout.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_int)]
        layout.restype = ctypes.c_char_p
        offset = ctypes.c_int()
        for index, (name, _) in enumerate(Config._fields_):
            with self.subTest(field=name):
                self.assertEqual(layout(index, ctypes.byref(offset)), name.encode("ascii"))
                self.assertEqual(offset.value, getattr(Config, name).offset)
        self.assertIsNone(layout(len(Config._fields_), ctypes.byref(offset)))


if __name__ == "__main__":
    unittest.main()
