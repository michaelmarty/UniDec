"""Editable list controls shared by several windows."""

import os
from copy import deepcopy

import wx
import wx.lib.mixins.listctrl as listmix

from unidec.modules.plotting.color_utils import get_luminance
from unidec.modules.gui_elements.file_drop import WindowFileDropTarget
from unidec.modules.gui_elements.modal_dialog import ModalDialog


class EditableListCtrl(wx.ListCtrl, listmix.ListCtrlAutoWidthMixin, listmix.TextEditMixin):
    def __init__(self, parent, id_value, pos=wx.DefaultPosition, size=wx.DefaultSize, style=0):
        wx.ListCtrl.__init__(self, parent, id_value, pos, size, style)
        listmix.ListCtrlAutoWidthMixin.__init__(self)
        listmix.TextEditMixin.__init__(self)

    def clear_list(self):
        self.DeleteAllItems()


def selected_rows(control):
    row = control.GetFirstSelected()
    count = control.GetSelectedItemCount()
    if count == 0:
        return []
    rows = [row]
    for _ in range(1, count):
        row = control.GetNextSelected(row)
        rows.append(row)
    return rows


def delete_rows(control, rows):
    for row in reversed(rows):
        control.DeleteItem(row)


def show_delete_menu(control):
    if hasattr(control, "popupID1"):
        menu = wx.Menu()
        menu.Append(control.popupID1, "Delete")
        control.PopupMenu(menu)
        menu.Destroy()


def set_row_text_colour(control, row, background):
    luminance = get_luminance(background, type=2)
    foreground = wx.Colour(250, 250, 250) if luminance < 135 else wx.Colour(0, 0, 0)
    control.SetItemTextColour(row, col=foreground)


def set_row_colour(control, row, rgb, contrast=True):
    color = wx.Colour(int(round(rgb[0] * 255)), int(round(rgb[1] * 255)),
                      int(round(rgb[2] * 255)), alpha=255)
    control.SetItemBackgroundColour(row, col=color)
    if contrast:
        set_row_text_colour(control, row, color)


def choose_row_colour(control, row):
    col = control.GetItemBackgroundColour(row)
    print("Color In:", col)
    col = wx.Colour(int(col[0]), int(col[1]), int(col[2]), alpha=int(col.alpha))
    data = wx.ColourData()
    data.SetColour(col)
    color = col
    dlg = wx.ColourDialog(None, data=data)
    if dlg.ShowModal() == wx.ID_OK:
        color = deepcopy(dlg.GetColourData().GetColour())
        print("Color Out", color)
    dlg.Destroy()
    control.SetItemBackgroundColour(row, col=color)
    rgba = color.Get(includeAlpha=True)
    set_row_text_colour(control, row, wx.Colour(rgba))
    return [channel / 255. for channel in rgba]


class CollectorFileListCtrl(EditableListCtrl):
    def populate(self, listctrldata, colors=None):
        self.DeleteAllItems()
        for i in range(len(listctrldata)):
            row = listctrldata[i]
            index = self.InsertItem(i, str(row[0]))
            self.SetItem(index, 1, str(row[1]))
            self.SetItem(index, 2, str(row[2]))
            try:
                self.SetItem(index, 3, str(row[3]))
            except (IndexError, ValueError, TypeError):
                self.SetItem(index, 3, self.default_last_column)
            self.SetItemData(index, i)
            if colors is not None:
                set_row_colour(self, index, colors[i], contrast=self.use_contrast)

    def _append_file(self, file_name, var1, var2):
        index = self.InsertItem(10000, str(file_name))
        self.SetItem(index, 1, str(var1))
        self.SetItem(index, 2, str(var2))
        self.SetItem(index, 3, self.default_last_column)


class ListPanel(wx.Panel):
    def layout_list(self):
        sizer = wx.BoxSizer(wx.VERTICAL)
        sizer.Add(self.list, 1, wx.EXPAND)
        self.SetSizer(sizer)
        self.SetAutoLayout(True)
        self.Bind(wx.EVT_LIST_ITEM_RIGHT_CLICK, self.on_right_click, self.list)

    def delete_selection(self):
        rows = selected_rows(self.list)
        self.selection = rows or [wx.NOT_FOUND]
        delete_rows(self.list, rows)

    def fill_down(self, column, selected_only=False):
        row = self.list.GetFirstSelected()
        if row == wx.NOT_FOUND:
            return
        value = self.list.GetItem(row, col=column).GetText()
        if selected_only:
            for _ in range(1, self.list.GetSelectedItemCount()):
                row = self.list.GetNextSelected(row)
                self.list.SetItem(row, column, value)
        else:
            for row in range(self.list.GetItemCount()):
                self.list.SetItem(row, column, value)


class CollectorListPanel(ListPanel):
    def on_popup_one(self, event):
        self.delete_selection()

    def on_popup_two(self, event):
        self.list.DeleteAllItems()


class DCDropTarget(WindowFileDropTarget):
    def OnDropFiles(self, x, y, filenames):
        count = len(filenames)
        if count == 1:
            path = filenames[0]
            fname = os.path.basename(path)
            if os.path.splitext(fname)[1] == ".json":
                print("Loading .json file:", fname)
                self.window.load(path)
                return 0
        if count == 0:
            print("Error in file drop", filenames)
            return 1
        for filename in filenames:
            self.window.ypanel.list.add_line(file_name=filename)
        return 0


class MarkerDialog(ModalDialog):
    def __init__(self, *args, **kwargs):
        ModalDialog.__init__(self, style=wx.DEFAULT_DIALOG_STYLE | wx.RESIZE_BORDER, *args, **kwargs)
        self.SetSize((285, 125))
        self.SetTitle("Pick the Peak Marker")

    def show_markers(self, markers):
        panel = wx.Panel(self)
        box = wx.StaticBox(panel, label="Marker Type")
        box_sizer = wx.StaticBoxSizer(box, orient=wx.VERTICAL)
        buttons = wx.BoxSizer(wx.HORIZONTAL)
        for i, marker in enumerate(markers):
            button = wx.Button(box, i, marker, size=(35, 35))
            buttons.Add(button, 0)
            button.Bind(wx.EVT_BUTTON, self.on_close)
        box_sizer.Add(buttons, 0)
        panel.SetSizer(box_sizer)
        self.Bind(wx.EVT_CLOSE, self.on_close_cancel)

        sizer = wx.BoxSizer(wx.VERTICAL)
        sizer.Add(panel, proportion=1, flag=wx.ALL | wx.EXPAND, border=5)
        self.SetSizer(sizer)
        return self.ShowModal()

    def on_close_cancel(self, e):
        self.EndModal(wx.ID_CANCEL)
