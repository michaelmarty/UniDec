import runpy
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from subprocess import CompletedProcess
from types import SimpleNamespace
from unittest.mock import DEFAULT, Mock, patch

from unidec import mcp_server
from unidec.mcp_server import (
    build_parser,
    create_server,
    main,
    register_collection_tools,
    register_tools,
    register_unichrom_tools,
)
from unidec.session import UniDecSession


EXPECTED_TOOLS = {
    "open_spectrum",
    "get_state",
    "get_parameters",
    "set_parameters",
    "run",
    "get_results",
    "get_plot",
    "get_run_manifest",
    "compare_runs",
    "export_regression_fixture",
    "save_state",
    "load_state",
}
GUI_TOOLS = {"get_gui_parameters", "set_gui_parameters", "run_gui"}
COLLECTION_TOOLS = {
    "open_collection",
    "get_collection_state",
    "get_parameters",
    "set_parameters",
    "run_collection",
    "get_collection_results",
    "get_collection_run_manifest",
    "compare_collection_runs",
    "export_collection_regression_fixture",
    "save_collection_checkpoint",
    "load_collection_checkpoint",
}
UNICHROM_TOOLS = {
    "open_chromatogram",
    "get_chromatogram_state",
    "get_parameters",
    "set_parameters",
    "create_time_windows",
    "run_unichrom",
    "get_unichrom_results",
    "get_unichrom_run_manifest",
    "compare_unichrom_runs",
    "export_unichrom_regression_fixture",
}


class FakeServer:
    def __init__(self):
        self.tools = {}

    def tool(self, **metadata):
        def decorate(function):
            self.tools[metadata["name"]] = (function, metadata)
            return function
        return decorate


class FakeSession:
    def __init__(self):
        self.calls = []

    def __getattr__(self, name):
        def call(*args):
            self.calls.append((name, args))
            return {"ok": True, "method": name, "args": list(args)}
        return call


class TestMCPAdapter(unittest.TestCase):
    def setUp(self):
        self.server = FakeServer()
        self.session = FakeSession()
        register_tools(self.server, self.session, lambda **values: values)

    def test_registers_only_the_bounded_tool_contract_with_annotations(self):
        self.assertEqual(set(self.server.tools), EXPECTED_TOOLS)
        read_only = {"get_state", "get_parameters", "get_results", "get_run_manifest", "compare_runs"}
        idempotent = read_only | {"get_plot"}
        for name, (_, metadata) in self.server.tools.items():
            annotations = metadata["annotations"]
            self.assertEqual(annotations["readOnlyHint"], name in read_only)
            self.assertEqual(annotations["idempotentHint"], name in idempotent)
            self.assertFalse(annotations["destructiveHint"])
            self.assertFalse(annotations["openWorldHint"])

    def test_every_tool_delegates_to_the_session(self):
        calls = {
            "open_spectrum": ("input.txt",),
            "get_state": (),
            "get_parameters": (["startz"],),
            "set_parameters": ({"startz": 5},),
            "run": ("process",),
            "get_results": (4,),
            "get_plot": ("mass_distribution",),
            "get_run_manifest": (3, True),
            "compare_runs": (3, 6),
            "export_regression_fixture": (3, "failure.json"),
            "save_state": ("checkpoint.zip",),
            "load_state": ("checkpoint.zip",),
        }
        for name, args in calls.items():
            function = self.server.tools[name][0]
            response = function(*args)
            self.assertTrue(response["ok"])
            self.assertEqual(response["method"], name)
        self.assertEqual([name for name, _ in self.session.calls], list(calls))
        self.assertEqual(self.server.tools["get_run_manifest"][0](3)["args"], [3, False])

    def test_native_failure_is_bounded_and_full_diagnostic_is_retained_by_operation(self):
        with tempfile.TemporaryDirectory() as directory:
            session = UniDecSession(working_directory=directory)
            engine = session.engine
            engine.config.filename = "spectrum.txt"
            engine.config.confname = "spectrum_conf.dat"
            engine.config.procflag = 1
            session._stage_revision["process"] = session.revision
            server = FakeServer()
            register_tools(server, session, lambda **values: values)
            run = server.tools["run"][0]
            manifest = server.tools["get_run_manifest"][0]

            long_error = "Invalid charge range\n" + "é" * 4000 + "\nReview the charge bounds."
            progress = "Iteration completed\n" * 500
            cases = (
                (progress, long_error, "Invalid charge range"),
                ("Invalid spectrum data", "", "Invalid spectrum data"),
            )
            for stdout, stderr, actionable in cases:
                with self.subTest(actionable=actionable), \
                        patch.object(engine, "check_badness", return_value=0), \
                        patch.object(engine, "export_config"), \
                        patch("unidec.modules.run_binary.subprocess.run",
                              return_value=CompletedProcess([], 12, stdout, stderr)), \
                        redirect_stdout(StringIO()) as protocol, redirect_stderr(StringIO()) as console:
                    response = run("deconvolve")
                    error = response["error"]
                    self.assertEqual(error["code"], "native_failed")
                    prefix, excerpt = error["message"].split(": ", 1)
                    self.assertEqual(prefix, "UniDec returned 12")
                    self.assertIn(actionable, excerpt)
                    self.assertLessEqual(len(excerpt.encode("utf-8")), 2048)
                    self.assertEqual(error, response["state"]["last_error"])
                    self.assertEqual(protocol.getvalue(), "")
                    self.assertIn("unidec Run Error: 12", console.getvalue())
                    self.assertNotIn(actionable, console.getvalue())
                    operation = error["operation_id"]
                    self.assertNotIn("native_diagnostic", manifest(operation)["manifest"])
                    self.assertEqual(manifest(operation, True)["manifest"]["native_diagnostic"],
                                     engine.last_run_diagnostic)
                    if stderr:
                        self.assertTrue(error["full_diagnostic_available"])
                        self.assertIn("[diagnostic truncated]", excerpt)
                        self.assertIn("Review the charge bounds.", excerpt)
                        self.assertNotIn("Iteration completed", excerpt)
                        first_operation = operation
                        first_diagnostic = stdout + stderr
                    else:
                        self.assertEqual(excerpt, stdout)
                        self.assertNotIn("full_diagnostic_available", error)

            self.assertEqual(manifest(first_operation, True)["manifest"]["native_diagnostic"],
                             first_diagnostic)

    def test_optional_gui_tools_delegate_to_the_separate_bridge(self):
        bridge = FakeSession()
        server = FakeServer()
        register_tools(server, self.session, lambda **values: values, gui_bridge=bridge)

        self.assertEqual(set(server.tools), EXPECTED_TOOLS | GUI_TOOLS)
        calls = {
            "get_gui_parameters": (["startz"],),
            "set_gui_parameters": ({"startz": 5},),
            "run_gui": ("all",),
        }
        for name, args in calls.items():
            response = server.tools[name][0](*args)
            self.assertTrue(response["ok"])
        self.assertEqual(
            bridge.calls,
            [
                ("get_parameters", (["startz"],)),
                ("set_parameters", ({"startz": 5},)),
                ("run", ("all",)),
            ],
        )
        get_annotations = server.tools["get_gui_parameters"][1]["annotations"]
        self.assertTrue(get_annotations["readOnlyHint"])
        self.assertTrue(get_annotations["idempotentHint"])

    def test_collection_tools_use_separate_names_and_delegate(self):
        server = FakeServer()
        register_collection_tools(server, self.session, lambda **values: values)
        self.assertEqual(set(server.tools), COLLECTION_TOOLS)
        calls = {
            "open_collection": ("project.hdf5",),
            "get_collection_state": (),
            "get_parameters": (["startz"],),
            "set_parameters": ({"startz": 5},),
            "run_collection": (),
            "get_collection_results": (4,),
            "get_collection_run_manifest": (3,),
            "compare_collection_runs": (3, 6),
            "export_collection_regression_fixture": (3, "failure.json"),
            "save_collection_checkpoint": ("checkpoint.hdf5",),
            "load_collection_checkpoint": ("checkpoint.hdf5",),
        }
        expected_methods = {
            "open_collection": "open_collection",
            "get_collection_state": "get_state",
            "get_parameters": "get_parameters",
            "set_parameters": "set_parameters",
            "run_collection": "run",
            "get_collection_results": "get_results",
            "get_collection_run_manifest": "get_run_manifest",
            "compare_collection_runs": "compare_runs",
            "export_collection_regression_fixture": "export_regression_fixture",
            "save_collection_checkpoint": "save_checkpoint",
            "load_collection_checkpoint": "load_checkpoint",
        }
        for name, args in calls.items():
            response = server.tools[name][0](*args)
            self.assertTrue(response["ok"])
            self.assertEqual(response["method"], expected_methods[name])
        read_only = {
            "get_collection_state", "get_parameters", "get_collection_results",
            "get_collection_run_manifest", "compare_collection_runs",
        }
        for name, (_, metadata) in server.tools.items():
            self.assertEqual(metadata["annotations"]["readOnlyHint"], name in read_only)

    def test_unichrom_tools_use_separate_names_and_delegate(self):
        server = FakeServer()
        register_unichrom_tools(server, self.session, lambda **values: values)
        self.assertEqual(set(server.tools), UNICHROM_TOOLS)
        calls = {
            "open_chromatogram": ("sample.mzML",),
            "get_chromatogram_state": (),
            "get_parameters": (["time_window"],),
            "set_parameters": ({"time_window": 1.0},),
            "create_time_windows": (1.0, 0.0, 5.0),
            "run_unichrom": (),
            "get_unichrom_results": (4,),
            "get_unichrom_run_manifest": (3,),
            "compare_unichrom_runs": (3, 6),
            "export_unichrom_regression_fixture": (3, "failure.json"),
        }
        expected_methods = {
            "open_chromatogram": "open_chromatogram",
            "get_chromatogram_state": "get_state",
            "get_parameters": "get_parameters",
            "set_parameters": "set_parameters",
            "create_time_windows": "create_time_windows",
            "run_unichrom": "run",
            "get_unichrom_results": "get_results",
            "get_unichrom_run_manifest": "get_run_manifest",
            "compare_unichrom_runs": "compare_runs",
            "export_unichrom_regression_fixture": "export_regression_fixture",
        }
        for name, args in calls.items():
            response = server.tools[name][0](*args)
            self.assertTrue(response["ok"])
            self.assertEqual(response["method"], expected_methods[name])

    def test_cli_requires_explicit_roots_and_supports_multiple_input_roots(self):
        arguments = build_parser().parse_args([
            "--input-root", "first", "--input-root", "second", "--working-directory", "work",
        ])
        self.assertEqual(arguments.input_roots, ["first", "second"])
        self.assertEqual(arguments.working_directory, "work")
        self.assertEqual(arguments.mode, "ms")

        arguments = build_parser().parse_args([
            "--input-root", "first", "--working-directory", "work",
            "--gui-bridge-file", "bridge.json",
        ])
        self.assertEqual(arguments.gui_bridge_file, "bridge.json")
        self.assertEqual(
            build_parser().parse_args([
                "--mode", "imms", "--input-root", "first", "--working-directory", "work",
            ]).mode,
            "imms",
        )
        self.assertEqual(
            build_parser().parse_args([
                "--mode", "cdms", "--input-root", "first", "--working-directory", "work",
            ]).mode,
            "cdms",
        )
        self.assertEqual(
            build_parser().parse_args([
                "--mode", "metaunidec", "--input-root", "first", "--working-directory", "work",
            ]).mode,
            "metaunidec",
        )
        self.assertEqual(
            build_parser().parse_args([
                "--mode", "unichrom", "--input-root", "first", "--working-directory", "work",
            ]).mode,
            "unichrom",
        )

    def test_direct_module_entry_point_dispatches_to_cli(self):
        with patch("sys.argv", [mcp_server.__file__, "--help"]), redirect_stdout(StringIO()) as output:
            with self.assertRaises(SystemExit) as result:
                runpy.run_path(mcp_server.__file__, run_name="__main__")

        self.assertEqual(result.exception.code, 0)
        self.assertIn("--input-root", output.getvalue())
        self.assertIn("--working-directory", output.getvalue())

    def test_cli_routes_each_mode_and_starts_stdio_server(self):
        roots = {"working_directory": "work", "allowed_input_roots": ["first", "second"]}
        for mode in ("ms", "imms", "cdms", "metaunidec", "unichrom"):
            with self.subTest(mode=mode), \
                    patch.multiple("unidec.mcp_server", UniDecSession=DEFAULT,
                                   UniDecCDSessionEngineAdapter=DEFAULT, GuiAgentBridgeClient=DEFAULT,
                                   create_server=DEFAULT) as startup, \
                    patch("unidec.modules.IMEng.UniDecIM") as im_engine, \
                    patch("unidec.modules.CDEng.UniDecCD") as cd_engine, \
                    patch("unidec.meta_session.MetaUniDecCollectionSession") as meta_session, \
                    patch("unidec.unichrom_session.UniChromSession") as chrom_session:
                argv = ["--input-root", "first", "--input-root", "second", "--working-directory", "work"]
                if mode == "ms":
                    argv += ["--gui-bridge-file", "bridge.json"]
                else:
                    argv += ["--mode", mode]
                main(argv)

                engine = adapter = bridge = None
                if mode == "ms":
                    startup["GuiAgentBridgeClient"].assert_called_once_with("bridge.json")
                    bridge = startup["GuiAgentBridgeClient"].return_value
                else:
                    startup["GuiAgentBridgeClient"].assert_not_called()
                if mode == "imms":
                    im_engine.assert_called_once_with(ignore_args=True, silent=True)
                    engine = im_engine.return_value
                else:
                    im_engine.assert_not_called()
                if mode == "cdms":
                    cd_engine.assert_called_once_with()
                    engine = cd_engine.return_value
                    startup["UniDecCDSessionEngineAdapter"].assert_called_once_with(engine)
                    adapter = startup["UniDecCDSessionEngineAdapter"].return_value
                else:
                    cd_engine.assert_not_called()
                    startup["UniDecCDSessionEngineAdapter"].assert_not_called()

                constructors = {
                    "ms": startup["UniDecSession"],
                    "metaunidec": meta_session,
                    "unichrom": chrom_session,
                }
                session_mode = mode if mode in constructors else "ms"
                for name, constructor in constructors.items():
                    if name == session_mode:
                        kwargs = {"engine": engine, "engine_adapter": adapter} if name == "ms" else {}
                        constructor.assert_called_once_with(**roots, **kwargs)
                    else:
                        constructor.assert_not_called()
                create = startup["create_server"]
                create.assert_called_once_with(
                    constructors[session_mode].return_value, gui_bridge=bridge,
                    collection=mode == "metaunidec", unichrom=mode == "unichrom", uccd=False,
                )
                create.return_value.run.assert_called_once_with(transport="stdio")

    def test_create_server_registers_tools_for_each_session_type(self):
        cases = (
            ({}, EXPECTED_TOOLS),
            ({"gui_bridge": FakeSession()}, EXPECTED_TOOLS | GUI_TOOLS),
            ({"collection": True}, COLLECTION_TOOLS),
            ({"unichrom": True}, UNICHROM_TOOLS),
            ({"uccd": True}, {"get_parameters", "set_parameters"}),
        )
        for options, expected in cases:
            with self.subTest(options=options):
                server = FakeServer()
                fast_mcp = Mock(return_value=server)
                sdk = {
                    "mcp.server.fastmcp": SimpleNamespace(FastMCP=fast_mcp),
                    "mcp.types": SimpleNamespace(ToolAnnotations=dict),
                }
                with patch.dict("sys.modules", sdk):
                    self.assertIs(create_server(self.session, **options), server)
                args, kwargs = fast_mcp.call_args
                self.assertEqual(args, ("UniDec",))
                self.assertTrue(kwargs["instructions"])
                self.assertEqual(set(server.tools), expected)

    def test_create_server_reports_missing_optional_dependency(self):
        with patch.dict("sys.modules", {"mcp.server.fastmcp": None}):
            with self.assertRaisesRegex(RuntimeError, "requires the optional agent dependencies") as error:
                create_server(self.session)
        self.assertIsInstance(error.exception.__cause__, ImportError)
        self.assertIn(".[agent]", str(error.exception))

    def test_imms_cli_exposes_and_validates_calibration_tools(self):
        server = FakeServer()
        server.run = Mock()
        sdk = {
            "mcp.server.fastmcp": SimpleNamespace(FastMCP=lambda *args, **kwargs: server),
            "mcp.types": SimpleNamespace(ToolAnnotations=lambda **kwargs: kwargs),
        }
        with tempfile.TemporaryDirectory(prefix="unidec-im-mcp-") as directory:
            with patch.dict("sys.modules", sdk), redirect_stderr(StringIO()):
                main(["--mode", "imms", "--input-root", directory, "--working-directory", directory])
            server.run.assert_called_once_with(transport="stdio")
            get_parameters = server.tools["get_parameters"][0]
            set_parameters = server.tools["set_parameters"][0]
            self.assertEqual(get_parameters(["twaveflag"])["schema"]["tnaught"]["text_key"], "tnaught")
            failed = set_parameters({"twaveflag": 5})
            self.assertEqual(failed["error"]["code"], "invalid_parameters")
            self.assertIn("tcal4", failed["error"]["message"])
            settings = {"twaveflag": 5, "tcal3": 0, "tcal4": 0.004, "edc": 0}
            result = set_parameters(settings)
            self.assertTrue(result["ok"], result)
            self.assertEqual(get_parameters(list(settings))["values"], settings)

    def test_uccd_cli_exposes_live_parameter_tools(self):
        server = FakeServer()
        server.run = Mock()
        sdk = {
            "mcp.server.fastmcp": SimpleNamespace(FastMCP=lambda *args, **kwargs: server),
            "mcp.types": SimpleNamespace(ToolAnnotations=lambda **kwargs: kwargs),
        }
        with tempfile.TemporaryDirectory(prefix="unidec-uccd-mcp-") as directory:
            with patch.dict("sys.modules", sdk), redirect_stderr(StringIO()):
                main(["--mode", "uccd", "--input-root", directory, "--working-directory", directory])
            server.run.assert_called_once_with(transport="stdio")
            self.assertEqual(set(server.tools), {"get_parameters", "set_parameters"})

            get_parameters = server.tools["get_parameters"][0]
            set_parameters = server.tools["set_parameters"][0]
            initial = get_parameters(["HTtimepad", "htbit"])
            self.assertIn("demultiplexmode", initial["schema"])
            self.assertEqual(initial["values"], {"HTtimepad": 0, "htbit": "3"})
            result = set_parameters({"HTtimepad": 2, "demultiplexmode": "MRS"})
            self.assertTrue(result["ok"], result)
            self.assertEqual(result["state"]["mode"], "uccd")
            failed = set_parameters({"HTtimepad": 4, "demultiplexmode": "invalid"})
            self.assertEqual(failed["error"]["code"], "invalid_parameters")
            self.assertEqual(get_parameters(["HTtimepad", "demultiplexmode"])["values"],
                             {"HTtimepad": 2.0, "demultiplexmode": "MRS"})


if __name__ == "__main__":
    unittest.main()
