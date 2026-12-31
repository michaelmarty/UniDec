"""Open a developer's test file when an app starts from a source checkout.

Settings come from an untracked ``dev_startup.json`` in the repository root. See
``docs/guides/gui-extensions.md``.
"""

import json
import sys
import traceback
from pathlib import Path

SETTINGS_NAME = "dev_startup.json"
STEPS = {
    "dataprep": "on_dataprep_button",
    "unidec": "on_unidec_button",
    "pick_peaks": "on_pick_peaks",
    "plot_peaks": "on_plot_peaks",
}


def repository_root():
    """Return the source checkout root, or None for a packaged or installed copy."""
    if getattr(sys, "frozen", False):
        return None
    package_root = Path(__file__).resolve().parents[2]
    if not (package_root / "pyproject.toml").is_file():
        return None
    # The development repository keeps this package in public/UniDec.
    return package_root.parents[1] if package_root.parent.name == "public" else package_root


def read_startup(name, root):
    """Return the data path and presenter method names for an app, or None."""
    settings_path = root / SETTINGS_NAME
    if not settings_path.is_file():
        return None
    settings = json.loads(settings_path.read_text(encoding="utf-8-sig"))
    if not isinstance(settings, dict):
        raise ValueError("the settings must be a JSON object")
    entry = settings.get(name)
    if not settings.get("enabled", True) or not entry:
        return None
    if not isinstance(entry, dict) or not isinstance(entry.get("file"), str):
        raise ValueError(f'{name} needs a "file" path')
    steps = entry.get("run", [])
    if not isinstance(steps, list) or any(not isinstance(step, str) or step not in STEPS for step in steps):
        raise ValueError(f'{name} "run" must be a list of these steps: {", ".join(STEPS)}')
    path = root / entry["file"]
    if not path.exists():
        raise FileNotFoundError(f"{path} does not exist")
    return path, [STEPS[step] for step in steps]


def run_dev_startup(presenter):
    """Open the configured file unless the app already has one or was told to skip arguments."""
    if presenter.dev_startup_name is None or presenter.ignore_args or presenter.infile or presenter.top_path:
        return
    root = repository_root()
    if root is None:
        return
    try:
        startup = read_startup(presenter.dev_startup_name, root)
    except (OSError, ValueError) as error:
        print(f"Skipped {SETTINGS_NAME}: {error}")
        return
    if startup is None:
        return
    path, methods = startup
    print(f"Opening {path} from {SETTINGS_NAME}")
    try:
        if hasattr(presenter, "open_file"):
            presenter.open_file(str(path))
        else:
            presenter.on_open_file(path.name, str(path.parent))
        for method in methods:
            getattr(presenter, method)()
    except Exception as error:
        traceback.print_exc()
        print(f"{SETTINGS_NAME} startup stopped: {error}")
