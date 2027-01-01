"""Folder tree for the Waters import wizard."""

import os

import wx

from unidec.modules.gui_elements.import_wizard import TreeCtrlPanel as TreeCtrlPanelBase


class TreeCtrl(wx.TreeCtrl):
    def __init__(self, parent, idval, pos, size, style):
        wx.TreeCtrl.__init__(self, parent, idval, pos, size, style)


class TreeCtrlPanel(TreeCtrlPanelBase):
    def __init__(self, parent, link):
        super().__init__(parent, link, TreeCtrl, (300, 300))

    def raw_description(self, path):
        add_lines = ''

        des_path = os.path.join(path, '_HEADER.TXT')
        if os.path.isfile(des_path):
            # get description from header
            f = open(des_path, 'r')  # , encoding="utf-8")
            lines = f.readlines()
            f.close()
            for line in lines:
                if line.startswith('$$ Sample Description:'):
                    add_lines += 'Description from Header File\n'
                    add_lines += '----------------------------------\n'
                    description = line.split('$$ Sample Description:')[1].strip()
                    add_lines += description + '\n\n'

        param_path = os.path.join(path, '_extern.inf')
        if os.path.isfile(param_path):
            # read in parameter file
            f = open(param_path, 'r')
            lines = f.readlines()
            f.close()
            add_lines += 'Instrument Parameter File\n'
            add_lines += '-------------------------------\n'
            for line in lines:
                add_lines += line  # + '\n'

        if add_lines != '':
            print("add_lines is blank")
        return add_lines
