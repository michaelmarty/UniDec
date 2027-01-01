"""File and folder selection dialogs."""

# uses "module as a singleton" approach to remember the default directory

import os
import re
from pathlib import PureWindowsPath

import wx
import wx.lib.agw.multidirdialog as MDD
import unidec.tools as ud

# setup a default path
default_dir = ""


# opens a dialog to save a file
def save_file_dialog(message="Save File", file_types="*.*", default_file=""):
    global default_dir

    dlg = wx.FileDialog(None, message, default_dir, default_file, file_types, wx.FD_SAVE | wx.FD_OVERWRITE_PROMPT)
    path = None
    if dlg.ShowModal() == wx.ID_OK:
        path = ud.smartdecode(dlg.GetPath())
        default_dir = ud.smartdecode(os.path.dirname(path))

    dlg.Destroy()
    return path


# opens a dialog to choose a single file
def open_file_dialog(message="Open File", file_types="*.*", default=None):
    global default_dir
    if default is None:
        dlg = wx.FileDialog(None, message, default_dir, "", file_types, wx.FD_OPEN | wx.FD_FILE_MUST_EXIST)
    else:
        dlg = wx.FileDialog(None, message, "", default, file_types, wx.FD_OPEN | wx.FD_FILE_MUST_EXIST)
    path = None
    if dlg.ShowModal() == wx.ID_OK:
        path = ud.smartdecode(dlg.GetPath())
        default_dir = ud.smartdecode(os.path.dirname(path))

    dlg.Destroy()
    return path


# opens a dialog to choose multiple files
def open_multiple_files_dialog(message="Open Files", file_type="*.*"):
    dlg = wx.FileDialog(None, message, "", "", file_type, wx.FD_OPEN | wx.FD_MULTIPLE | wx.FD_FILE_MUST_EXIST)
    file_names = None
    if dlg.ShowModal() == wx.ID_OK:
        file_names = dlg.GetPaths()
        print("Files:", file_names)
    dlg.Destroy()
    return file_names


# opens a dialog to choose a directory
def open_dir_dialog(message="Select a Folder"):
    global default_dir
    dlg = wx.DirDialog(None, message, default_dir)
    path = None
    if dlg.ShowModal() == wx.ID_OK:
        path = ud.smartdecode(dlg.GetPath())
        default_dir = path

    dlg.Destroy()
    return path


def open_multiple_dir_dialog(message, default):
    if default is None:
        global default_dir
        default = default_dir
    dlg = MDD.MultiDirDialog(None, message=message, defaultPath=default,
                             agwStyle=MDD.DD_MULTIPLE | MDD.DD_DIR_MUST_EXIST)
    #dlg = wx.DirDialog(None, message, default, wx.DD_MULTIPLE)
    dirs = None
    if dlg.ShowModal() == wx.ID_OK:
        dirs = []
        for path in dlg.GetPaths():
            path = ud.smartdecode(path)
            parts = PureWindowsPath(path).parts
            drive = re.fullmatch(r".*\(([a-zA-Z]):\)", parts[0])
            if drive:
                path = str(PureWindowsPath(drive[1] + ":\\", *parts[1:]))
            dirs.append(path)
    dlg.Destroy()
    return dirs


def open_single_dir_dialog(message, default):
    global default_dir
    dlg = wx.DirDialog(None, message, default)
    # dlg=MDD.MultiDirDialog(None,message=message,defaultPath=default,agwStyle=MDD.DD_NEW_DIR_BUTTON)
    directory = None
    if dlg.ShowModal() == wx.ID_OK:
        directory = ud.smartdecode(dlg.GetPath())
        default_dir = directory
    dlg.Destroy()
    return directory

# TODO: Simple Figure Dialog App to feed into parsers
