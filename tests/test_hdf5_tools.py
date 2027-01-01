import ctypes
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import h5py
import numpy as np

from unidec.modules import hdf5_tools


class TestRepackHdf5(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.path = self.root / "project.temp.hdf5"  # The old code edited ".hdf5" inside the name.
        self.noise = np.random.default_rng(4).random(200_000)

    def write_bloated(self):
        """Write a project whose large dataset was replaced by a smaller one."""
        with h5py.File(self.path, "w") as hdf:
            hdf.attrs["root"] = "UniDec"
            hdf.attrs["bytes"] = np.bytes_("fixed")
            hdf.attrs["empty"] = h5py.Empty("f")
            config = hdf.create_group("config")
            config.attrs["massbins"] = np.array([10.0])
            dataset = hdf.create_group("ms_dataset")
            dataset.attrs["num"] = 2
            hdf5_tools.replace_dataset(dataset, "mass_grid", np.tile(self.noise, (8, 1)))
            hdf["later"] = 1  # Keeps the freed space away from the end of the file.
        with h5py.File(self.path, "r+") as hdf:
            dataset = hdf["ms_dataset"]
            hdf5_tools.replace_dataset(dataset, "mass_grid", self.noise)
            dataset["mass_grid"].attrs["units"] = "Da"
            dataset["mass_grid"].attrs["labels"] = ["a", "é"]
            dataset.create_dataset("grow", data=np.arange(12).reshape(3, 4), maxshape=(None, 4), chunks=(2, 4),
                                   compression="gzip", compression_opts=7, shuffle=True, fletcher32=True)
            dataset.create_dataset("nan", data=[np.nan, -0.0, np.inf])
            dataset.create_dataset("names", data=["one", "two"], dtype=h5py.string_dtype())
            dataset.create_dataset("scalar", data=3)
            dataset.create_dataset("empty", data=h5py.Empty("f"))
            dataset.create_dataset("none", data=np.zeros((0, 2)))
            hdf5_tools.replace_dataset(dataset, "unprocessed", np.array([]))  # Every new project has these.
            hdf["same"] = dataset["nan"]
            hdf["soft"] = h5py.SoftLink("/ms_dataset/nan")
            hdf["dangling"] = h5py.SoftLink("/missing")
            hdf["external"] = h5py.ExternalLink("other.hdf5", "/x")

    def assert_untouched(self, original):
        self.assertEqual(self.path.read_bytes(), original)
        self.assertEqual(os.listdir(self.root), [self.path.name])

    def test_repack_removes_unused_space_and_keeps_all_contents(self):
        self.write_bloated()
        before = self.path.stat().st_size
        self.assertTrue(hdf5_tools.needs_repacking(self.path))

        saved = hdf5_tools.repack_hdf5(self.path)

        self.assertEqual(before - saved, self.path.stat().st_size)
        self.assertLess(self.path.stat().st_size, before / 4)
        self.assertFalse(hdf5_tools.needs_repacking(self.path))
        self.assertEqual(os.listdir(self.root), [self.path.name])
        with h5py.File(self.path) as hdf:
            self.assertEqual(set(hdf), {"config", "later", "ms_dataset", "same", "soft", "dangling", "external"})
            self.assertEqual(set(hdf.attrs), {"root", "bytes", "empty"})
            self.assertEqual(hdf.attrs["root"], "UniDec")
            self.assertEqual(hdf.attrs["bytes"], b"fixed")
            self.assertEqual(hdf.attrs["empty"], h5py.Empty("f"))
            np.testing.assert_array_equal(hdf["config"].attrs["massbins"], [10.0])
            dataset = hdf["ms_dataset"]
            self.assertEqual(dataset.attrs["num"], 2)
            np.testing.assert_array_equal(dataset["mass_grid"], self.noise)
            self.assertEqual(dataset["mass_grid"].compression, "gzip")
            self.assertEqual(dataset["mass_grid"].attrs["units"], "Da")
            self.assertEqual(list(dataset["mass_grid"].attrs["labels"]), ["a", "é"])
            grow = dataset["grow"]
            np.testing.assert_array_equal(grow, np.arange(12).reshape(3, 4))
            self.assertEqual((grow.maxshape, grow.chunks, grow.compression_opts, grow.shuffle, grow.fletcher32),
                             ((None, 4), (2, 4), 7, True, True))
            np.testing.assert_array_equal(dataset["nan"], [np.nan, -0.0, np.inf])
            self.assertEqual(list(dataset["names"].asstr()), ["one", "two"])
            self.assertEqual(dataset["scalar"][()], 3)
            self.assertIsNone(dataset["empty"].shape)
            self.assertEqual(dataset["none"].shape, (0, 2))
            self.assertEqual(dataset["unprocessed"].shape, (0,))
            self.assertEqual(hdf["same"], dataset["nan"])
            self.assertEqual(hdf.get("soft", getlink=True).path, "/ms_dataset/nan")
            self.assertEqual(hdf.get("dangling", getlink=True).path, "/missing")
            self.assertEqual(hdf.get("external", getlink=True).filename, "other.hdf5")

    def test_compact_and_small_files_are_kept(self):
        with h5py.File(self.path, "w") as hdf:
            hdf["values"] = np.arange(4)
        original = self.path.read_bytes()
        self.assertFalse(hdf5_tools.needs_repacking(self.path))
        self.assertEqual(hdf5_tools.repack_hdf5(self.path), 0)
        self.assert_untouched(original)

    def test_failures_keep_the_original_and_remove_the_copy(self):
        self.write_bloated()
        original = self.path.read_bytes()
        real_copy = hdf5_tools._copy_contents

        def change_value(source, target):
            real_copy(source, target)
            target["ms_dataset/mass_grid"][5] += 1e-9

        def change_attribute(source, target):
            real_copy(source, target)
            target["config"].attrs["massbins"] = 11.0

        def lose_dataset(source, target):
            real_copy(source, target)
            del target["ms_dataset/scalar"]

        def split_link(source, target):
            real_copy(source, target)
            del target["same"]
            target["same"] = target["ms_dataset/nan"][()]

        for damage in (change_value, change_attribute, lose_dataset, split_link):
            with self.subTest(damage=damage.__name__), patch.object(hdf5_tools, "_copy_contents", damage):
                with self.assertRaisesRegex(ValueError, "does not match"):
                    hdf5_tools.repack_hdf5(self.path)
                self.assert_untouched(original)
        with patch.object(hdf5_tools, "_copy_contents", side_effect=OSError("disk full")):
            with self.assertRaisesRegex(OSError, "disk full"):
                hdf5_tools.repack_hdf5(self.path)
        self.assert_untouched(original)
        with patch.object(hdf5_tools, "_replace_file", side_effect=PermissionError("locked")):
            with self.assertRaisesRegex(PermissionError, "locked"):
                hdf5_tools.repack_hdf5(self.path)
        self.assert_untouched(original)

    def test_a_file_changed_during_the_copy_is_kept(self):
        self.write_bloated()
        real_copy = hdf5_tools._copy_contents

        def copy_then_change(source, target):
            real_copy(source, target)
            os.utime(self.path, (1, 1))

        original = self.path.read_bytes()
        with patch.object(hdf5_tools, "_copy_contents", copy_then_change):
            with self.assertRaisesRegex(OSError, "changed"):
                hdf5_tools.repack_hdf5(self.path)
        self.assert_untouched(original)

    def test_another_program_cannot_write_until_the_file_is_replaced(self):
        self.write_bloated()
        write = "import sys, h5py\nwith h5py.File(sys.argv[1], 'r+') as hdf: hdf['later'][()] = 99"
        results = []

        def write_during(name):
            real = getattr(hdf5_tools, name)

            def run(*args):
                results.append(subprocess.run([sys.executable, "-c", write, str(self.path)], capture_output=True))
                return real(*args)
            return patch.object(hdf5_tools, name, run)

        with write_during("_copy_contents"), write_during("_replace_file"):
            self.assertGreater(hdf5_tools.repack_hdf5(self.path), 0)

        self.assertEqual(len(results), 2)
        for result in results:
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(b"unable to", result.stderr)
        subprocess.run([sys.executable, "-c", write, str(self.path)], check=True)
        with h5py.File(self.path, "r") as hdf:
            self.assertEqual(hdf["later"][()], 99)

    def test_only_one_repack_runs_at_a_time(self):
        self.write_bloated()
        real_replace = hdf5_tools._replace_file

        def replace(new, path):
            with self.assertRaisesRegex(FileExistsError, "Another window"):
                hdf5_tools.repack_hdf5(self.path)
            real_replace(new, path)

        with patch.object(hdf5_tools, "_replace_file", replace):
            self.assertGreater(hdf5_tools.repack_hdf5(self.path), 0)
        self.assertEqual(os.listdir(self.root), [self.path.name])

    @unittest.skipUnless(os.name == "nt", "Only Windows can stop partway through the replacement")
    def test_partial_replacement_never_loses_the_project(self):
        for other_file in (False, True):
            with self.subTest(other_file=other_file):
                self.write_bloated()

                def fail(path, new, *_):  # The old file is gone and the new one has not moved.
                    os.rename(path.value, self.root / "gone")
                    if other_file:
                        self.path.write_bytes(b"unrelated")
                    ctypes.set_last_error(1176)
                    return 0

                with patch.object(hdf5_tools.ctypes, "WinDLL") as library:
                    library.return_value.ReplaceFileW = fail
                    if other_file:
                        with self.assertRaisesRegex(OSError, "complete file is now .*repacking"):
                            hdf5_tools.repack_hdf5(self.path)
                        self.assertEqual(self.path.read_bytes(), b"unrelated")
                    else:
                        hdf5_tools.repack_hdf5(self.path)
                survivor = Path(f"{self.path}.repacking") if other_file else self.path
                with h5py.File(survivor, "r") as hdf:
                    np.testing.assert_array_equal(hdf["ms_dataset/mass_grid"], self.noise)
                (self.root / "gone").unlink()

    def test_read_only_linked_and_ordered_files_are_kept(self):
        self.write_bloated()
        original = self.path.read_bytes()
        self.path.chmod(0o444)
        try:
            with self.assertRaisesRegex(PermissionError, "read-only"):
                hdf5_tools.repack_hdf5(self.path)
        finally:
            self.path.chmod(0o644)
        self.assert_untouched(original)

        alias = self.root / "alias.hdf5"
        os.link(self.path, alias)
        with self.assertRaisesRegex(OSError, "hard link"):
            hdf5_tools.repack_hdf5(self.path)
        self.assertTrue(os.path.samefile(self.path, alias))
        alias.unlink()
        self.assert_untouched(original)

        with h5py.File(self.path, "w", track_order=True) as hdf:
            hdf["z"], hdf["a"] = 1, 2
        original = self.path.read_bytes()
        with self.assertRaisesRegex(ValueError, "order"):
            hdf5_tools.repack_hdf5(self.path)
        self.assert_untouched(original)

    def test_damaged_open_and_unsupported_files_are_kept(self):
        self.path.write_bytes(b"not an HDF5 file")
        with self.assertRaises(OSError):
            hdf5_tools.repack_hdf5(self.path)
        self.assert_untouched(b"not an HDF5 file")

        self.write_bloated()
        with h5py.File(self.path, "r+"):
            pass  # Opening for writing rewrites the header.
        original = self.path.read_bytes()
        with h5py.File(self.path, "r+"):
            with self.assertRaises(OSError):
                hdf5_tools.repack_hdf5(self.path)
        self.assert_untouched(original)

        with h5py.File(self.path, "r+") as hdf:
            hdf["reference"] = hdf["config"].ref
        original = self.path.read_bytes()
        with self.assertRaisesRegex(ValueError, "does not match"):
            hdf5_tools.repack_hdf5(self.path)
        self.assert_untouched(original)


if __name__ == "__main__":
    unittest.main()
