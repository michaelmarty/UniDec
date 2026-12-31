"""Open UniDecImporter fixtures through the specialized GUI presenters."""

import importlib.util
import json
import os
import subprocess
import sys
import textwrap
import unittest
from pathlib import Path

from tests._test_support import has_gui_display, importer_fixture


UNIDEC_ROOT = Path(__file__).resolve().parents[1]


@unittest.skipUnless(has_gui_display(), "wxPython requires a graphical display")
class TestImporterGUIWorkflows(unittest.TestCase):
    def _fixtures(self, specs):
        return [
            (name, str(importer_fixture(self, *relative_parts)))
            for name, relative_parts in specs
        ]

    def _run_gui_script(self, script, fixtures, timeout=300):
        env = os.environ.copy()
        env["UNIDEC_GUI_TEST_FIXTURES"] = json.dumps(fixtures)
        result = subprocess.run(
            [sys.executable, "-c", textwrap.dedent(script)],
            cwd=UNIDEC_ROOT,
            env=env,
            capture_output=True,
            text=True,
            timeout=timeout,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        for line in result.stdout.splitlines():
            if line.startswith("UNIDEC_GUI_SKIP:"):
                self.skipTest(line.removeprefix("UNIDEC_GUI_SKIP:"))

    def test_unideccd_opens_supported_importer_formats(self):
        specs = [('npz', ('CDMS', 'test_npz_cdms.npz'))]

        self._run_gui_script(
            """
            import json
            import os
            import shutil
            import tempfile
            from pathlib import Path
            from unittest.mock import patch

            import numpy as np
            from unidec.UniDecCD import UniDecCDApp

            def stage(source, root, label):
                source = Path(source)
                folder = root / label
                folder.mkdir()
                target = folder / source.name
                if source.is_dir():
                    shutil.copytree(source, target)
                else:
                    try:
                        os.link(source, target)
                    except OSError:
                        shutil.copy2(source, target)
                return target

            fixtures = json.loads(os.environ["UNIDEC_GUI_TEST_FIXTURES"])
            with patch.object(UniDecCDApp, "on_load_default", lambda self, *args, **kwargs: None):
                app = UniDecCDApp(ignore_args=True)
            try:
                with tempfile.TemporaryDirectory(prefix="unideccd-importers-") as directory:
                    root = Path(directory)
                    for label, source in fixtures:
                        path = stage(source, root, label)
                        try:
                            with patch.object(app, "on_dataprep_button"):
                                app.on_open_file(None, None, path=str(path), refresh=True)
                            assert app.eng.darray.ndim == 2, label
                            assert app.eng.darray.shape[1] == 5, label
                            with np.load(source, allow_pickle=False) as archive:
                                expected = archive["data"]
                            expected = expected[expected[:, 1] > 0]
                            actual = app.eng.farray
                            assert len(actual) == len(expected), label
                            np.testing.assert_allclose([actual[:, 0].min(), actual[:, 0].max()],
                                                       [expected[:, 0].min(), expected[:, 0].max()])
                            np.testing.assert_allclose(actual[:, 1].sum(), expected[:, 1].sum())
                            np.testing.assert_allclose(actual[:, :2], expected[:, :2])
                        finally:
                            app.eng.importer.close()
            finally:
                app.view.Destroy()
                app.wx_app.Yield()
                app.wx_app.Destroy()
            """,
            self._fixtures(specs),
        )

    @unittest.skipUnless(
        importlib.util.find_spec("isogen.protein_mods") is not None,
        "IsoDecGUI requires pyisogen with isogen.protein_mods",
    )
    def test_isodec_opens_supported_importer_formats(self):
        specs = [('txt', ('SingleScan', 'test_txt.txt'))]

        self._run_gui_script(
            """
            import json
            import os
            import sys
            import tempfile
            from pathlib import Path

            import numpy as np
            from UniDecImporter.ImporterFactory import VendorReaderUnavailableError

            sys.argv = ["isodec"]
            from unidec.IsoDecGUI import IsoDecPres

            fixtures = json.loads(os.environ["UNIDEC_GUI_TEST_FIXTURES"])
            app = IsoDecPres()
            try:
                with tempfile.TemporaryDirectory(prefix="isodec-importers-") as directory:
                    for label, source in fixtures:
                        try:
                            app.eng.outfile = str(Path(directory, label, "output"))
                            try:
                                app.on_open_file(source, refresh=True, silent=True)
                            except VendorReaderUnavailableError as error:
                                if label != "agilent-d":
                                    raise
                                print(f"UNIDEC_GUI_SKIP:{label}: {error}")
                                continue
                            finally:
                                app.eng.outfile = None
                            data = app.eng.data.rawdata
                            assert data.ndim == 2, label
                            assert data.shape[1] == 2, label
                            expected = np.loadtxt(source)
                            assert len(data) == len(expected), label
                            np.testing.assert_allclose(data[[0, -1], 0], expected[[0, -1], 0])
                            np.testing.assert_allclose(data[:, 1].sum(), expected[:, 1].sum())
                            np.testing.assert_allclose(data, expected)
                        finally:
                            app.isodeceng.reader.close()
            finally:
                app.view.Destroy()
                app.wx_app.Yield()
                app.wx_app.Destroy()
            """,
            self._fixtures(specs),
        )

    def test_unichrom_opens_supported_importer_formats(self):
        specs = [('mzml', ('test_mzml.mzML',))]

        self._run_gui_script(
            """
            import json
            import os
            import shutil
            import tempfile
            from pathlib import Path
            from unittest.mock import patch

            import numpy as np
            from UniDecImporter.ImporterFactory import VendorReaderUnavailableError
            from unidec.UniChrom import ChromApp

            def stage(source, root, label):
                source = Path(source)
                folder = root / label
                folder.mkdir()
                target = folder / source.name
                if source.is_dir():
                    shutil.copytree(source, target)
                else:
                    try:
                        os.link(source, target)
                    except OSError:
                        shutil.copy2(source, target)
                return target

            fixtures = json.loads(os.environ["UNIDEC_GUI_TEST_FIXTURES"])
            with patch.object(ChromApp, "on_load_default", lambda self, *args, **kwargs: None):
                app = ChromApp(ignore_args=True)
            try:
                with tempfile.TemporaryDirectory(prefix="unichrom-importers-") as directory:
                    root = Path(directory)
                    for label, source in fixtures:
                        path = stage(source, root, label)
                        try:
                            try:
                                app.open_file(str(path), batch=True, refresh=True)
                            except VendorReaderUnavailableError as error:
                                if label != "agilent-d":
                                    raise
                                print(f"UNIDEC_GUI_SKIP:{label}: {error}")
                                continue
                            assert app.eng.chromdat.chrom_support, label
                            assert app.eng.ticdat.ndim == 2, label
                            assert app.eng.ticdat.shape[1] == 2, label
                            from tests.test_importer_workflows import first_xml_spectrum
                            import xml.etree.ElementTree as ET

                            # The mzML stores its TIC as two independently decodable arrays.
                            import base64
                            import zlib
                            tic_arrays = []
                            for _, element in ET.iterparse(source, events=("end",)):
                                if element.tag.rsplit("}", 1)[-1] != "chromatogram":
                                    continue
                                if element.get("id") != "TIC":
                                    continue
                                for binary in element.iter():
                                    if binary.tag.rsplit("}", 1)[-1] != "binaryDataArray":
                                        continue
                                    names = {node.get("name") for node in binary.iter()}
                                    if not {"time array", "intensity array"}.intersection(names):
                                        continue
                                    payload = next(node.text for node in binary.iter()
                                                   if node.tag.rsplit("}", 1)[-1] == "binary")
                                    raw = base64.b64decode(payload)
                                    if "zlib compression" in names:
                                        raw = zlib.decompress(raw)
                                    tic_arrays.append(np.frombuffer(raw, dtype="<f8" if "64-bit float" in names else "<f4"))
                            expected_tic = np.column_stack(tic_arrays)
                            assert len(app.eng.ticdat) == 424, label
                            np.testing.assert_allclose(app.eng.ticdat, expected_tic)
                            np.testing.assert_allclose(app.eng.ticdat[:, 1].sum(), expected_tic[:, 1].sum())
                            expected = first_xml_spectrum(Path(source))
                            expected = expected[expected[:, 0] > 10]
                            actual = app.eng.get_data_from_scans([1, 1])
                            assert len(actual) == len(expected), label
                            np.testing.assert_allclose(actual[[0, -1], 0], expected[[0, -1], 0])
                            np.testing.assert_allclose(actual[:, 1].sum(), expected[:, 1].sum())
                        finally:
                            app.eng.chromdat.close()
            finally:
                app.view.Destroy()
                app.wx_app.Yield()
                app.wx_app.Destroy()
            """,
            self._fixtures(specs),
        )


if __name__ == "__main__":
    unittest.main()
