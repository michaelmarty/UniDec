"""Folder tree for the MetaUniDec import wizard."""

import wx

from unidec.modules.gui_elements.import_wizard import TreeCtrlPanel as TreeCtrlPanelBase


class TreeCtrl(wx.TreeCtrl):
    def __init__(self, parent, id, pos, size, style):
        wx.TreeCtrl.__init__(self, parent, id, pos, size, style)


class TreeCtrlPanel(TreeCtrlPanelBase):
    include_files = True

    def __init__(self, parent, link):
        super().__init__(parent, link, TreeCtrl, (600, 300))

    def raw_description(self, path):
        print("add_lines is blank")
        return ""
