"""Drag-and-drop file handling for the application windows."""

import os

import wx


class WindowFileDropTarget(wx.FileDropTarget):
    def __init__(self, window):
        wx.FileDropTarget.__init__(self)
        self.window = window


class SpectrumFileDropTarget(WindowFileDropTarget):
    def OnDropFiles(self, x, y, filenames):
        if len(filenames) != 1:
            self._drop_multiple(filenames)
            return 0

        path = filenames[0]
        directory, fname = os.path.split(path)
        extension = os.path.splitext(fname)[1]
        if extension == ".raw" and os.path.isdir(path):
            print("Opening .raw file:", fname)
            self.window.pres.on_raw_open(0, path)
        elif fname == "conf.dat" or fname.endswith("_conf.dat"):
            print("Importing Configuration File:", path)
            self.window.pres.import_config(path)
        elif extension == ".zip":
            print("Loading State:", fname)
            self.window.pres.on_load_state(0, path)
        else:
            self.window.pres.on_open_file(fname, directory)
        return 0

    def _drop_multiple(self, filenames):
        print("Error in file drop", filenames)


class BatchSpectrumFileDropTarget(SpectrumFileDropTarget):
    def _drop_multiple(self, filenames):
        if len(filenames) == 0:
            super()._drop_multiple(filenames)
        elif os.path.splitext(filenames[0])[1] == ".raw" and os.path.isdir(filenames[0]):
            self._drop_raw_batch(filenames)
        else:
            print("Running batch mode")
            self.window.pres.on_batch(batchfiles=filenames)

    def _drop_raw_batch(self, filenames):
        print("Batch converting raw to txt")
        self.window.pres.on_batch_raw(0, filenames, clip=False)
