"""UniDecPrep spectrum denoiser (experimental), for the denoiseflag option of data processing.

The denoiser is a native library with trained weights that is not part of UniDec. Set UNIDEC_PREP_DIR to a folder
with the library (udpdn.dll, libudpdn.so or libudpdn.dylib) and the weights (unidecprep.udpdn). Without them,
available() is False, the option is hidden in the GUI, and denoise() raises DenoiserUnavailable.
"""

import ctypes
import os
import platform
import threading

import numpy as np

WEIGHTS_NAME = "unidecprep.udpdn"
if platform.system() == "Windows":
    LIBRARY_NAME = "udpdn.dll"
elif platform.system() == "Darwin":
    LIBRARY_NAME = "libudpdn.dylib"
else:
    LIBRARY_NAME = "libudpdn.so"

_ERRORS = {1: "cannot read the weights file", 2: "not a supported .udpdn file", 3: "out of memory",
           4: "bad input (m/z must be finite, positive and increasing)"}

_lock = threading.Lock()
_lib = None
_models = {}


class DenoiserUnavailable(RuntimeError):
    """The denoiser library or weights are not installed (see UNIDEC_PREP_DIR)."""


def prep_dir():
    """Folder named by UNIDEC_PREP_DIR, or an empty string."""
    return os.environ.get("UNIDEC_PREP_DIR", "")


def library_path():
    return os.path.join(prep_dir(), LIBRARY_NAME) if prep_dir() else ""


def weights_path(weights=None):
    """weights if given, else unidecprep.udpdn in UNIDEC_PREP_DIR."""
    if weights:
        return weights
    return os.path.join(prep_dir(), WEIGHTS_NAME) if prep_dir() else ""


def available(weights=None):
    """True when the library and the weights files exist."""
    lib, w = library_path(), weights_path(weights)
    return bool(lib) and os.path.isfile(lib) and bool(w) and os.path.isfile(w)


def _load_library():
    global _lib
    if _lib is None:
        path = library_path()
        if not path or not os.path.isfile(path):
            raise DenoiserUnavailable("UniDecPrep denoiser library not found. Set UNIDEC_PREP_DIR to its folder.")
        lib = ctypes.CDLL(path)
        vp, d = ctypes.c_void_p, ctypes.c_double
        lib.udpdn_load.restype = vp
        lib.udpdn_load.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_size_t]
        lib.udpdn_free.argtypes = [vp]
        lib.udpdn_info.restype = ctypes.c_char_p
        lib.udpdn_info.argtypes = [vp, ctypes.c_char_p]
        lib.udpdn_denoise.restype = ctypes.c_int
        lib.udpdn_denoise.argtypes = [vp, vp, vp, ctypes.c_int, vp, ctypes.c_int, ctypes.POINTER(d)]
        lib.udpdn_set_threads.argtypes = [ctypes.c_int]
        _lib = lib
    return _lib


def _load_model(weights=None):
    path = weights_path(weights)
    if not path or not os.path.isfile(path):
        raise DenoiserUnavailable(f"UniDecPrep denoiser weights not found: {path or WEIGHTS_NAME}")
    lib = _load_library()
    key = os.path.abspath(path)
    if key not in _models:
        err = ctypes.create_string_buffer(512)
        model = lib.udpdn_load(key.encode(), err, len(err))
        if not model:
            raise RuntimeError(f"Could not load UniDecPrep weights {key}: {err.value.decode(errors='replace')}")
        _models[key] = model
    return lib, _models[key]


def model_info(key, weights=None):
    """Header value of the weights file, such as "name" or "sha256", or None."""
    with _lock:
        lib, model = _load_model(weights)
        value = lib.udpdn_info(model, key.encode())
    return value.decode() if value is not None else None


def denoise(data, weights=None, gate=True):
    """Denoised copy of a profile spectrum (N x 2 array of m/z and intensity).

    Points with non-finite values or m/z <= 0 are dropped, the rest are sorted by m/z, and duplicate m/z values are
    merged by summing their intensities. Negative intensities are treated as zero. The result is in the input's
    units on that m/z axis. With gate (default), a spectrum that is already clean comes back unchanged.
    """
    data = np.asarray(data, dtype=np.float64)
    if data.ndim != 2 or data.shape[1] < 2:
        raise ValueError("denoise expects an N x 2 array of m/z and intensity")
    data = data[:, :2]
    data = data[np.all(np.isfinite(data), axis=1) & (data[:, 0] > 0)]
    if len(data) == 0:
        return data.copy()
    mz, inverse = np.unique(data[:, 0], return_inverse=True)
    intensity = np.zeros(len(mz))
    np.add.at(intensity, inverse, np.maximum(data[:, 1], 0))
    mz, intensity = np.ascontiguousarray(mz), np.ascontiguousarray(intensity)
    out = np.zeros_like(intensity)
    alpha = ctypes.c_double()
    with _lock:
        lib, model = _load_model(weights)
        rc = lib.udpdn_denoise(model, mz.ctypes.data, intensity.ctypes.data, len(mz), out.ctypes.data,
                               0 if gate else 1, ctypes.byref(alpha))
    if rc != 0:
        raise RuntimeError(f"UniDecPrep denoiser failed: {_ERRORS.get(rc, f'error {rc}')}")
    if alpha.value <= 0:
        print("UniDecPrep denoiser: spectrum already clean, returned unchanged")
    return np.column_stack((mz, out))
