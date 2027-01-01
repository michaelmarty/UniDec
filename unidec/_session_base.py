"""Workspace and mutation helpers for headless UniDec sessions."""

from pathlib import Path
import threading
import uuid


class _SessionBase:
    _allow_workspace_input = False

    def __init__(self, working_directory, allowed_input_roots):
        self.working_directory = Path(working_directory).resolve()
        self.working_directory.mkdir(parents=True, exist_ok=True)
        if allowed_input_roots is None:
            allowed_input_roots = (self.working_directory,)
        self.allowed_input_roots = tuple(Path(root).resolve() for root in allowed_input_roots)
        if not self.allowed_input_roots:
            raise ValueError("At least one allowed input root is required")
        invalid_roots = [root for root in self.allowed_input_roots if not root.is_dir()]
        if invalid_roots:
            raise ValueError(f"Input roots must be existing directories: {invalid_roots}")

        self.session_id = uuid.uuid4().hex
        self.status = "empty"
        self.revision = 0
        self.operation_id = 0
        self.last_error = None
        self._lock = threading.Lock()
        self._stage_revision = {"process": None, "deconvolve": None, "pick_peaks": None}

    @staticmethod
    def _is_within(path, root):
        try:
            path.relative_to(root)
            return True
        except ValueError:
            return False

    def _input_path(self, path):
        resolved = Path(path).resolve()
        roots = self.allowed_input_roots
        if self._allow_workspace_input:
            roots = roots + (self.working_directory,)
        if not any(self._is_within(resolved, root) for root in roots):
            raise ValueError(f"Path is outside the permitted input roots: {resolved}")
        return resolved

    def _output_path(self, path):
        candidate = Path(path)
        if not candidate.is_absolute():
            candidate = self.working_directory / candidate
        resolved = candidate.resolve()
        if not self._is_within(resolved, self.working_directory):
            raise ValueError(f"Path is outside the working directory: {resolved}")
        return resolved

    def _failure(self, code, message, operation_id=None, set_error=True):
        error = {"code": code, "message": str(message)}
        if operation_id is not None:
            error["operation_id"] = operation_id
        if set_error:
            self.last_error = error
            self.status = "error"
        return {"ok": False, "error": error, "state": self._state()}

    def _begin_mutation(self):
        if not self._lock.acquire(blocking=False):
            return None
        self.operation_id += 1
        self.status = "running"
        self.last_error = None
        return self.operation_id

    def _invalidate_results(self):
        for stage in self._stage_revision:
            self._stage_revision[stage] = None
