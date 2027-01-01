"""Reading, writing, and compacting of HDF5 project files."""

import ctypes
import os
import shutil
from contextlib import contextmanager

import h5py
import numpy as np


def replace_dataset(group, name, data):
    if name in list(group.keys()):
        del group[name]
    group.create_dataset(name, data=data, compression="gzip")
    pass


def replace_dataset_strings(group, name, data):
    if name in list(group.keys()):
        del group[name]
    asciilist = [n.encode("ascii", "ignore") for n in data]
    group.create_dataset(name, data=asciilist)
    pass


def get_dataset(group, name):
    try:
        if name in list(group.keys()):
            data = group.get(name)[:]
        else:
            data = np.array([])
    except:
        data = np.array([])
    return np.array(data)


def get_data(f, group, dataset):
    with h5py.File(f) as hdf:
        return get_dataset(hdf.require_group(group), dataset)


def get_mass_data(f):
    x = get_data(f, "ms_dataset", "mass_axis")
    y = get_data(f, "ms_dataset", "mass_sum")
    return np.transpose([x, y])


def get_metadata(f, key):
    with h5py.File(f) as hdf:
        g = hdf["ms_dataset"]
        return np.array([g[str(i)].attrs[key] for i in range(g.attrs["num"])])


def get_num(f):
    with h5py.File(f) as hdf:
        return hdf["ms_dataset"].attrs["num"]


def read_attr(thing, string, config):
    if config is not None and string in config.attrs:
        val = config.attrs.get(string)
        if isinstance(val, np.ndarray):
            return val[0]
        else:
            return val
    else:
        return thing


def get_param(f, parameter):
    with h5py.File(f) as hdf:
        return read_attr(None, parameter, hdf.get("config"))


def unused_space(path):
    """Estimate the bytes in an HDF5 file that no current object uses.

    HDF5 does not shrink a file when datasets are deleted or replaced.
    """
    used = 0

    def add(_, item):
        nonlocal used
        used += 4096  # Allow for the headers and chunk index of each object.
        if isinstance(item, h5py.Dataset):
            used += item.id.get_storage_size()

    with h5py.File(path, "r") as hdf:
        hdf.visititems(add)
    return max(os.path.getsize(path) - used, 0)


def needs_repacking(path):
    """Return whether more than half of the file, and at least 5 MB, is unused."""
    unused = unused_space(path)
    return unused > 5e6 and unused > os.path.getsize(path) / 2


def _same_values(first, second):
    first, second = np.asarray(first), np.asarray(second)
    if first.dtype != second.dtype or first.shape != second.shape:
        return False
    if first.dtype.hasobject:
        return np.array_equal(first, second)
    return first.tobytes() == second.tobytes()


def _same_attributes(first, second):
    return set(first.attrs) == set(second.attrs) and all(
        _same_values(first.attrs[name], second.attrs[name]) for name in first.attrs)


def _same_dataset(first, second):
    for name in ("shape", "dtype", "maxshape", "chunks", "compression", "compression_opts", "shuffle", "fletcher32"):
        if getattr(first, name) != getattr(second, name):
            return False
    if h5py.check_ref_dtype(first.dtype) is not None:
        return False  # References are not checked, so do not replace a file that has them.
    if not first.size:
        return True
    if first.shape == ():
        return _same_values(first[()], second[()])
    # Compare in parts so that large datasets do not have to fit in memory.
    parts = first.iter_chunks() if first.chunks else (
        slice(start, start + 1024) for start in range(0, len(first), 1024))
    return all(_same_values(first[part], second[part]) for part in parts)


def _same_group(first, second, seen):
    if not _same_attributes(first, second) or set(first) != set(second):
        return False
    for name in first:
        links = [group.get(name, getlink=True) for group in (first, second)]
        if type(links[0]) is not type(links[1]):
            return False
        if not isinstance(links[0], h5py.HardLink):
            if vars(links[0]) != vars(links[1]):
                return False
            continue
        items = first[name], second[name]
        address, copied = (h5py.h5o.get_info(item.id).addr for item in items)
        if address in seen:  # A second link to an object must still share its copy.
            if seen[address] != copied:
                return False
            continue
        seen[address] = copied
        if type(items[0]) is not type(items[1]):
            return False
        if isinstance(items[0], h5py.Group):
            if not _same_group(*items, seen):
                return False
        elif isinstance(items[0], h5py.Dataset):
            if not (_same_attributes(*items) and _same_dataset(*items)):
                return False
    return True


def _copy_contents(source, target):
    """Copy everything in one step, so that links within the file stay links."""
    holder = "unidec_repack"
    source.copy(source["/"], target, holder)
    for name in list(target[holder]):
        target.move(f"{holder}/{name}", f"/{name}")
    for name in target[holder].attrs:
        attribute = h5py.h5a.open(target[holder].id, name.encode())
        value = np.empty(attribute.shape or (), attribute.dtype)
        if attribute.shape is None:
            target.attrs[name] = target[holder].attrs[name]
            continue
        attribute.read(value)
        target.attrs.create(name, value, dtype=attribute.dtype)
    del target[holder]


@contextmanager
def _no_writers(path):
    """Keep every other HDF5 program from opening the file for writing, or fail if one has."""
    if os.name == "nt":
        import _winapi
        # Read access that lets others read or replace the file, but not write to it.
        handle = _winapi.CreateFile(path, _winapi.GENERIC_READ, 0x1 | 0x4, 0, _winapi.OPEN_EXISTING, 0, 0)
        try:
            yield
        finally:
            _winapi.CloseHandle(handle)
    else:
        import fcntl
        with open(path, "rb") as file:
            fcntl.flock(file, fcntl.LOCK_SH | fcntl.LOCK_NB)  # HDF5 locks the files it writes to.
            yield


class _OnlyCopyError(OSError):
    """The replacement stopped partway, so the new copy may be the only complete one."""


def _replace_file(new, path):
    """Put a new file in place of one that _no_writers holds."""
    if os.name != "nt":
        os.replace(new, path)
        return
    # os.replace fails on Windows while the old file is held.
    kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    if kernel32.ReplaceFileW(ctypes.c_wchar_p(path), ctypes.c_wchar_p(new), None, 0, None, None):
        return
    error = ctypes.WinError(ctypes.get_last_error())
    if error.winerror not in (1176, 1177) and os.path.exists(path):
        raise error
    # Windows can remove the old file before it fails.
    try:
        os.rename(new, path)  # Fails if another program has made a new file there.
    except OSError as rename_error:
        raise _OnlyCopyError(f"The complete file is now {new}. {rename_error}") from error


def repack_hdf5(path):
    """Rewrite an HDF5 file without its unused space.

    The new file replaces the old one only after every link, attribute, and value
    in it matches. No other program can write to the file until then. An error
    leaves the original file as it was, or says where the complete file is.

    :param path: HDF5 file that is not open
    :return: Bytes saved, or 0 if the file was already compact and was kept
    """
    path = os.path.realpath(path)
    if not os.access(path, os.W_OK):
        raise PermissionError("The file is read-only.")
    # The fixed name lets only one program at a time repack the file.
    temporary = path + ".repacking"
    try:
        open(temporary, "xb").close()
    except FileExistsError:
        raise FileExistsError(f"Another window may be compacting the file. If not, check {temporary}, "
                              "which an interrupted run left behind.") from None
    remove_copy = True
    try:
        with _no_writers(path):
            before = os.stat(path)
            if before.st_nlink > 1:
                raise OSError("The file has another name (a hard link), which would keep the old contents.")
            with h5py.File(path, "r") as source:
                if source.mode != "r":  # Linux and macOS reuse a handle this program has open.
                    raise OSError("The file is still open for writing.")
                if source.userblock_size:
                    raise ValueError("The file has a user block, which cannot be copied.")
                properties = source["/"].id.get_create_plist()
                if properties.get_link_creation_order() or properties.get_attr_creation_order():
                    raise ValueError("The file records the order of its contents, which cannot be copied.")
                with h5py.File(temporary, "w") as target:
                    _copy_contents(source, target)
                with h5py.File(temporary, "r") as target:
                    if not _same_group(source["/"], target["/"], {}):
                        raise ValueError("The new copy does not match the file.")
            saved = before.st_size - os.path.getsize(temporary)
            if saved <= 0:
                return 0
            after = os.stat(path)
            if (after.st_size, after.st_mtime_ns) != (before.st_size, before.st_mtime_ns):
                raise OSError("The file changed while it was being copied.")
            shutil.copymode(path, temporary)
            remove_copy = False
            try:
                _replace_file(temporary, path)
            except _OnlyCopyError:
                raise
            except BaseException:
                remove_copy = True
                raise
            return saved
    finally:
        if remove_copy:
            os.remove(temporary)
