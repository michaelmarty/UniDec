import json
from io import BytesIO
from pathlib import Path
import tempfile
import threading
import unittest
from unittest.mock import MagicMock, Mock, patch

from unidec import gui_agent_bridge
from unidec.gui_agent_bridge import GuiAgentBridgeClient, GuiAgentBridgeServer

class DeferredPresenter:
    def __init__(self):
        self.dispatched = threading.Event()
        self.complete = None

    def dispatch_agent_request(self, action, request, on_complete=None):
        self.complete = on_complete
        self.dispatched.set()


class TestGuiAgentBridgeProtocol(unittest.TestCase):
    def test_overlapping_command_returns_busy(self):
        with tempfile.TemporaryDirectory(prefix="unidec-gui-bridge-") as directory:
            presenter = DeferredPresenter()
            server = GuiAgentBridgeServer(
                presenter,
                Path(directory, "bridge.json"),
                command_timeout=5,
            )
            server.start()
            try:
                client = GuiAgentBridgeClient(server.descriptor_path, timeout=5)
                first_response = {}

                def run_first():
                    first_response.update(client.get_parameters(["startz"]))

                first_thread = threading.Thread(target=run_first)
                first_thread.start()
                self.assertTrue(presenter.dispatched.wait(timeout=2))

                second_response = client.set_parameters({"startz": 5})
                self.assertFalse(second_response["ok"])
                self.assertEqual(second_response["error"]["code"], "busy")

                presenter.complete({"ok": True, "values": {"startz": 1}})
                first_thread.join(timeout=2)
                self.assertFalse(first_thread.is_alive())
                self.assertTrue(first_response["ok"])
            finally:
                server.stop()


class TestGuiAgentBridgeErrors(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.descriptor = Path(directory.name) / "bridge.json"
        self.presenter = Mock()
        self.server = GuiAgentBridgeServer(self.presenter, self.descriptor, command_timeout=0)
        self.client = GuiAgentBridgeClient(self.descriptor)

    def request(self, action="run", **fields):
        return json.dumps({"token": self.server.token, "action": action, **fields}).encode("utf-8")

    def test_server_rejects_invalid_requests_before_dispatch(self):
        cases = (
            (b"", "invalid_request"),
            (b" " * (gui_agent_bridge._MAX_REQUEST_BYTES + 1), "invalid_request"),
            (b"\xff", "invalid_request"),
            (b"{", "invalid_request"),
            (b"[]", "invalid_request"),
            (b"{}", "unauthorized"),
            (self.request(token="different"), "unauthorized"),
            (self.request(token="café"), "unauthorized"),
            (self.request(action=None), "invalid_request"),
        )
        for payload, code in cases:
            with self.subTest(code=code, payload_bytes=len(payload)):
                result = self.server._handle_request(payload)
                self.assertFalse(result["ok"])
                self.assertEqual(result["error"]["code"], code)
        self.presenter.dispatch_agent_request.assert_not_called()

    def test_dispatch_failure_releases_lock(self):
        def complete(action, request, on_complete):
            on_complete({"ok": True, "stage": request["stage"]})

        dispatch = self.presenter.dispatch_agent_request
        dispatch.side_effect = [RuntimeError("GUI is closing")]
        result = self.server._handle_request(self.request(stage="pick"))
        self.assertEqual(result["error"], {"code": "dispatch_failed", "message": "GUI is closing"})
        dispatch.side_effect = complete
        self.assertEqual(self.server._handle_request(self.request(stage="pick")), {"ok": True, "stage": "pick"})

    def test_timeout_holds_lock_until_presenter_completes(self):
        presenter = DeferredPresenter()
        self.server.presenter = presenter
        original_thread = threading.Thread
        workers = []

        def create_thread(*args, **kwargs):
            worker = original_thread(*args, **kwargs)
            workers.append(worker)
            return worker

        with patch.object(gui_agent_bridge.threading, "Thread", side_effect=create_thread):
            result = self.server._handle_request(self.request())
        self.assertEqual(result["error"]["code"], "timeout")
        self.assertEqual(self.server._handle_request(self.request())["error"]["code"], "busy")
        presenter.complete({"ok": True})
        worker, = workers
        worker.join(timeout=2)
        self.assertFalse(worker.is_alive())
        self.assertTrue(self.server._command_lock.acquire(blocking=False))
        self.server._command_lock.release()

    def test_stop_only_removes_its_own_descriptor(self):
        for payload in (b"\xff", b"{", b"[]", b'{"token": "another server"}',
                        json.dumps({"token": "café"}).encode("utf-8"), b"{}"):
            with self.subTest(payload=payload):
                self.descriptor.write_bytes(payload)
                self.server.stop()
                self.assertEqual(self.descriptor.read_bytes(), payload)
        self.descriptor.write_text(json.dumps({"token": self.server.token}), encoding="utf-8")
        self.server.stop()
        self.assertFalse(self.descriptor.exists())
        self.server.stop()

    def test_client_reports_missing_or_invalid_descriptors(self):
        self.assertEqual(self.client.run("all")["error"]["code"], "gui_unavailable")
        valid = {"version": 2, "host": "127.0.0.1", "port": 12345, "token": "test"}
        for descriptor in ([], {}, {"version": 2}, {**valid, "host": "localhost"}, {**valid, "port": "12345"},
                           {**valid, "port": 65536}, {**valid, "token": None}):
            with self.subTest(descriptor=descriptor):
                self.descriptor.write_text(json.dumps(descriptor), encoding="utf-8")
                result = self.client.run("all")
                self.assertEqual(result["error"]["code"], "gui_unavailable")
                self.assertIn(str(self.descriptor.resolve()), result["error"]["message"])

    def test_client_reports_connection_and_response_errors(self):
        descriptor = {"version": 2, "host": "127.0.0.1", "port": 12345, "token": "test"}
        self.descriptor.write_text(json.dumps(descriptor), encoding="utf-8")
        with patch.object(gui_agent_bridge.socket, "create_connection", side_effect=OSError("unavailable")):
            self.assertEqual(self.client.run("all")["error"]["code"], "gui_unavailable")
        for response in (b"", b" " * (gui_agent_bridge._MAX_REQUEST_BYTES + 1), b"\xff", b"{", b"[]"):
            with self.subTest(response_bytes=len(response)):
                connection = MagicMock()
                socket = connection.__enter__.return_value
                socket.makefile.return_value = BytesIO(response)
                with patch.object(gui_agent_bridge.socket, "create_connection", return_value=connection) as connect:
                    result = self.client.run("all")
                connect.assert_called_once_with(("127.0.0.1", 12345), timeout=self.client.timeout)
                self.assertEqual(result["error"]["code"], "invalid_response")
                request = json.loads(socket.sendall.call_args.args[0])
                self.assertEqual(request, {"token": "test", "action": "run", "stage": "all"})


if __name__ == "__main__":
    unittest.main()
