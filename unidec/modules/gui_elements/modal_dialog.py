"""Base class for dialogs that are shown once and return a result."""

import wx


class ModalDialog(wx.Dialog):
    """Dialog that destroys itself after ShowModal returns.

    Close handlers should only call EndModal. On macOS, destroying the window while its modal loop is still running
    frees it before the result is read, and ShowModal returns a random number.
    """

    def ShowModal(self):
        try:
            return super().ShowModal()
        finally:
            self.Destroy()
