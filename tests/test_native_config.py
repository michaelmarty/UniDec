"""The ctypes Config mirror in unidecwrapper matches the native struct."""

import ctypes
import unittest


class TestNativeConfigLayout(unittest.TestCase):
    def test_ctypes_config_layout_matches_native(self):
        from unidec.modules.unidecwrapper import Config, unideclib

        unideclib.ConfigSize.restype = ctypes.c_int
        self.assertEqual(ctypes.sizeof(Config), unideclib.ConfigSize())


if __name__ == "__main__":
    unittest.main()
