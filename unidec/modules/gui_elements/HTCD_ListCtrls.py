"""List of extracted chromatograms for the UniChromCD window."""

import wx
import numpy as np
import matplotlib as mpl

from unidec.modules.gui_elements.list_controls import (
    EditableListCtrl, ListPanel, choose_row_colour, selected_rows, set_row_colour,
)


class YValueListCtrl(EditableListCtrl):
    def __init__(self, parent, id_value, config=None, pos=wx.DefaultPosition, size=wx.DefaultSize, style=0):
        super().__init__(parent, id_value, pos, size, style)
        self.config = config
        self.InsertColumn(0, "")
        self.InsertColumn(1, "Label")
        self.InsertColumn(2, "Sum")
        # self.InsertColumn(3, "Name")
        self.SetColumnWidth(0, width=30)
        self.SetColumnWidth(1, width=175)
        self.SetColumnWidth(2, width=50)
        # self.SetColumnWidth(3, width=75)
        self.freeze_reorder = False
        self.parent = parent

    def populate(self, cc):
        self.DeleteAllItems()
        cc.len = len(cc.chromatograms)
        self.data = cc
        for i in range(0, cc.len):
            c = cc.chromatograms[i]
            if c.ignore:
                continue
            index = self.InsertItem(cc.len, str(c.index))
            try:
                self.SetItem(index, 1, str(c.label))
            except:
                self.SetItem(index, 1, "")

            try:
                self.SetItem(index, 2, str(c.sum))
            except:
                self.SetItem(index, 2, str(-1))
            '''
            try:
                self.SetItem(index, 3, s.name)
            except:
                self.SetItem(index, 3, "")'''
            self.SetItemData(index, i)
            color = c.color
            if color is not None:
                try:
                    color = mpl.colors.to_rgba(color)
                except Exception as e:
                    if type(color) is str or type(color) is np.str_:
                        color = str(color)
                        if "," in color:
                            color = np.fromstring(color[1:-1], sep=",", dtype=float)
                        elif " " in color:
                            color = np.fromstring(color[1:-1], sep=" ", dtype=float)
                        else:
                            print("Color not be recognized:", color)
                            color = [0, 0, 0, 1]
                    else:
                        print("Color not recognized:", color)
                        print(e)
                        print(type(color))
                        color = [0, 0, 0, 1]
                    c.color = color

                set_row_colour(self, index, color)

    def get_data(self):
        return self.data


class ListCtrlPanel(ListPanel):
    def __init__(self, parent, pres, size=(200, 400)):
        super().__init__(parent, -1, style=wx.WANTS_CHARS)
        id_value = wx.ID_ANY
        self.pres = pres
        self.config = self.pres.eng.config

        self.list = YValueListCtrl(self, id_value, config=self.config, size=size, style=wx.LC_REPORT | wx.BORDER_NONE)
        self.list.data = self.pres.eng.cc

        self.layout_list()

        self.popupID1 = wx.NewIdRef()
        self.popupID4 = wx.NewIdRef()
        self.popupID5 = wx.NewIdRef()
        self.popupID6 = wx.NewIdRef()
        self.popupID7 = wx.NewIdRef()
        self.popupID10 = wx.NewIdRef()
        self.popupID11 = wx.NewIdRef()

        self.Bind(wx.EVT_MENU, self.on_popup_one, id=self.popupID1)
        self.Bind(wx.EVT_MENU, self.on_popup_four, id=self.popupID4)
        self.Bind(wx.EVT_MENU, self.on_popup_five, id=self.popupID5)
        self.Bind(wx.EVT_MENU, self.on_popup_six, id=self.popupID6)
        self.Bind(wx.EVT_MENU, self.on_popup_seven, id=self.popupID7)
        self.Bind(wx.EVT_MENU, self.on_popup_ten, id=self.popupID10)
        self.Bind(wx.EVT_MENU, self.on_popup_eleven, id=self.popupID11)

    def on_right_click(self, event):
        if hasattr(self, "popupID1"):
            menu = wx.Menu()
            menu.Append(self.popupID4, "Ignore")
            menu.Append(self.popupID5, "Isolate")
            menu.Append(self.popupID6, "Repopulate")
            menu.AppendSeparator()

            menu.Append(self.popupID10, "Autocorrelation")

            menu.AppendSeparator()
            menu.Append(self.popupID7, "Change Color")

            menu.AppendSeparator()
            menu.Append(self.popupID1, "Delete")
            menu.Append(self.popupID11, "Delete All")

            self.PopupMenu(menu)
            menu.Destroy()

    def get_selected(self):
        return [self.list.GetItemData(row) for row in selected_rows(self.list)]

    def on_popup_one(self, event):
        selection = self.get_selected()
        if selection:
            self.list.data.chromatograms = np.delete(self.list.data.chromatograms, selection)
            self.on_popup_six()

    def on_popup_eleven(self, event):
        self.list.data.chromatograms = []
        self.pres.on_ignore_repopulate()

    def on_popup_four(self, event):
        selection = self.get_selected()
        if not selection:
            return
        chromatograms = self.list.data.chromatograms
        for index in selection:
            chromatograms[index].ignore = True
        if all(c.ignore for c in chromatograms):
            print("Ignored everything; repopulating...")
            self.on_popup_six()
        else:
            self.pres.on_ignore_repopulate()

    def on_popup_five(self, event):
        selection = set(self.get_selected())
        if selection:
            for index, chromatogram in enumerate(self.list.data.chromatograms):
                chromatogram.ignore = index not in selection
            self.pres.on_ignore_repopulate()

    def on_popup_six(self, event=None):
        for chromatogram in self.list.data.chromatograms:
            chromatogram.ignore = False
        self.pres.on_ignore_repopulate()

    def on_popup_seven(self, event=None):
        row = self.list.GetFirstSelected()
        if row != wx.NOT_FOUND:
            index = self.list.GetItemData(row)
            self.list.data.chromatograms[index].color = choose_row_colour(self.list, row)
            self.pres.on_ignore_repopulate()

    def on_popup_ten(self, event=None):
        row = self.list.GetFirstSelected()
        if row != wx.NOT_FOUND:
            self.pres.on_autocorr2(self.list.GetItemData(row))
