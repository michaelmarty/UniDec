"""Discover input files and write UniDec output artifacts."""

import fnmatch
import os
import platform
import zipfile

import numpy as np


def commonprefix(args):
    if platform.system() == "Windows":
        sep = "\\"
    else:
        sep = "/"
    return os.path.commonprefix(args).rpartition(sep)[0]


def match_files(directory, string, exclude=None):
    files = []
    for file in os.listdir(directory):
        if fnmatch.fnmatch(file, string):
            if exclude is None or exclude not in file:
                files.append(file)
    return np.array(files)


def match_dirs_recursive(topdir, ending=".raw"):
    found_dirs = []
    for root, dirs, files in os.walk(topdir):
        for d in dirs:
            if d.endswith(ending):
                found_dirs.append(os.path.join(root, d))
    return np.array(found_dirs)


def match_files_recursive(topdir, ending=".raw"):
    found_files = []
    for root, dirs, files in os.walk(topdir):
        for f in files:
            if f.endswith(ending):
                found_files.append(os.path.join(root, f))
    return np.array(found_files)


def get_unidec_output_path(source_path, name):
    """Return a short-name run artifact, falling back to its legacy path."""
    return get_unidec_output_path_from_header(os.path.splitext(source_path)[0], name)


def get_unidec_output_path_from_header(header, name):
    """Resolve a run artifact when the caller already removed the source extension."""
    folder = header + "_unidecfiles"
    short_path = os.path.join(folder, name)
    if os.path.exists(short_path):
        return short_path
    return os.path.join(folder, os.path.basename(header) + "_" + name)


def zipdir(path, zip_handle):
    """Add the directory's top-level files to an open ZIP archive."""
    with os.scandir(path) as entries:
        for entry in entries:
            if entry.is_file():
                zip_handle.write(entry.path, arcname=os.path.relpath(entry.path, path))


def zip_folder(save_path, directory=None):
    """Write the directory's top-level files to a new or replacement ZIP archive."""
    if directory is None:
        directory = os.getcwd()
    print("Zipping directory:", directory)
    with zipfile.ZipFile(save_path, 'w') as archive:
        zipdir(directory, archive)
    print("File saved to: " + str(save_path))


def dataexport(datatop, fname, header=""):
    try:
        np.savetxt(fname, datatop, fmt='%f', header=header)
    except:
        path = os.path.join(os.getcwd(), fname)
        path = "\\\\?\\%s" % path
        np.savetxt(path, datatop, fmt='%f', header=header)
        print("NOTE: Your path length might exceed the limit for Windows. Please shorten your file name.")


def dataexportbin(datatop, fname):
    try:
        datatop.astype(np.single).tofile(fname, sep="")
    except:
        path = os.path.join(os.getcwd(), fname)
        path = "\\\\?\\%s" % path
        datatop.astype(np.single).tofile(path, sep="")
        print("NOTE: Your path length might exceed the limit for Windows. Please shorten your file name.")


def savetxt(fname, datatop):
    try:
        np.savetxt(fname, datatop)
    except:
        path = os.path.join(os.getcwd(), fname)
        path = "\\\\?\\%s" % path
        np.savetxt(path, datatop)
        print("NOTE: Your path length might exceed the limit for Windows. Please shorten your file name.")
