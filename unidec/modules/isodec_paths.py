"""Prefer the IsoDec and IsoGen source folders beside this checkout, when present."""
from pathlib import Path
import sys

_local_isodec = Path(__file__).resolve().parents[3] / "IsoDec"
if (_local_isodec / "isodec" / "__init__.py").is_file():
    sys.path.insert(0, str(_local_isodec))
_local_isogen = _local_isodec / "extern" / "IsoGen"
if (_local_isogen / "isogen" / "__init__.py").is_file():
    sys.path.insert(0, str(_local_isogen))
