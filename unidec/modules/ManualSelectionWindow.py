import sys
import wx.lib.mixins.listctrl as listmix
import wx
import numpy as np
from matplotlib.patches import Rectangle
# import matplotlib.cm as cm
import matplotlib as mpl
from scipy.spatial.distance import euclidean

from unidec.modules.plotting import PlottingWindow
from unidec.modules.isolated_packages import FileDialogs
import unidec.tools as ud

__author__ = 'Michael.Marty'

"""
Window for defining the manual assignments.
"""


def closest(x, y, manlist):
    """
    For manlist of manual assignments and an (x,y) point, finds the nearest manual assignment.
    Used in correcting overlapping rectanges.
    :param x: Float
    :param y: Float
    :param manlist: Array of manual assignment for IMMS (N x 5)
    :return: out, pos

    out is the line in manlist that is closest.
    pos is the position of the line in manlist.
    """
    u = np.array([x, y])
    mindist = sys.maxsize
    out = None
    pos = 0
    for i, l in enumerate(manlist):
        v = np.array([l[0], l[2]])
        dist = euclidean(u, v)
        if dist < mindist:
            mindist = dist
            out = l
            pos = i
    return out, pos


# NEED FIXING
def correctassignments(manlist, xdat, ydat):
    """
    Correct the manual assignments so that they are not overlapping in IM-MS.
    :param manlist: List of manual assignments in (N x 5) array.
    :param xdat: x-axis (m/z)
    :param ydat: y-axis (arrival time)
    :return: manlist3, a new array of values corrected to eliminate overlap.
    """
    manlist2 = []
    for l in manlist:
        row = [l[0], l[0], l[2], l[2], l[4]]
        manlist2.append(row)
    manlist2 = np.array(manlist2)

    for i, x in enumerate(xdat):
        for j, y in enumerate(ydat):
            l, pos = closest(x, y, manlist)
            if abs(x - l[0]) < l[1] and abs(y - l[2]) < l[3]:
                if x < manlist2[pos, 0]:
                    manlist2[pos, 0] = x
                if x > manlist2[pos, 1]:
                    manlist2[pos, 1] = x
                if y < manlist2[pos, 2]:
                    manlist2[pos, 2] = y
                if y > manlist2[pos, 3]:
                    manlist2[pos, 3] = y
    manlist3 = []
    for l in manlist2:
        xwin = (l[1] - l[0]) / 2.
        ywin = (l[3] - l[2]) / 2.
        row = [l[0] + xwin, xwin, l[2] + ywin, ywin, l[4]]
        manlist3.append(row)
    return np.array(manlist3)


def range_overlap(a_min, a_max, b_min, b_max):
    """
    Checks whether two specific ranges of [a_min,a_max] and [b_min,b_max] overlap.
    :param a_min:
    :param a_max:
    :param b_min:
    :param b_max:
    :return: True if overlapping, False if not.
    """
    return not ((a_min > b_max) or (b_min > a_max))


def checkoverlap(l1, l2):
    """
    Check whether two lines of manual assignments are overlapping.
    :param l1: Line 1 (1 x 5)
    :param l2: Line 2 (1 x 5)
    :return: True if overlapping, False if not.
    """
    return range_overlap(l1[0], l1[1], l2[0], l2[1]) and range_overlap(l1[2], l1[3], l2[2], l2[3])


def detectoverlap(manlist):
    """
    For a list of IM-MS manual assignments, check if any of the rectangles are overlapping.
    :param manlist: Array of manual assignments (N x 5)
    :return: True if overlapping, False if not.
    """
    manlist2 = []
    for l in manlist:
        row = [l[0] - l[1], l[0] + l[1], l[2] - l[3], l[2] + l[3], l[4]]
        manlist2.append(row)
    manlist2 = np.array(manlist2)

    for l1 in manlist2:
        for l2 in manlist2:
            if np.all(np.array(l1) != np.array(l2)) and checkoverlap(l1, l2):
                print("Overlap of rectangles detected")
                print(l1, l2)
                return True
    return False


class _SelectionListCtrl(wx.ListCtrl, listmix.ListCtrlAutoWidthMixin, listmix.TextEditMixin):
    _assigned_charge = False

    def __init__(self, parent, id_value, pos=wx.DefaultPosition, size=wx.DefaultSize, style=0, imflag=0):
        wx.ListCtrl.__init__(self, parent, id_value, pos, size, style)
        self.imflag = imflag
        listmix.ListCtrlAutoWidthMixin.__init__(self)
        listmix.TextEditMixin.__init__(self)

        if imflag == 0:
            columns = [("m/z value (Th)", 100), ("+/-", 100)]
        else:
            axis_label = "Arrival Time (ms)" if imflag == 1 else "Charge"
            columns = [("m/z value (Th)", 90), ("+/-", 50), (axis_label, 105), ("+/-", 50)]
        if self._assigned_charge:
            columns.append(("Charge", 100 if imflag == 0 else 75))
        for index, (label, _) in enumerate(columns):
            align = wx.LIST_FORMAT_RIGHT if imflag != 0 and index in (0, 2) else wx.LIST_FORMAT_LEFT
            self.InsertColumn(index, label, align)
        for index, (_, width) in enumerate(columns):
            self.SetColumnWidth(index, width)

    def clear(self):
        self.DeleteAllItems()

    def add_line(self, line=None):
        if not line:
            line = [0, 0, 0, 0]
        index = self.InsertItem(10000, str(line[0]))
        for column in range(1, self._input_column_count()):
            # A new two-dimensional manual range starts with charge zero.
            value = 0 if column == 4 else line[column]
            self.SetItem(index, column, str(value))

    def populate(self, data, colors=None):
        self.DeleteAllItems()
        columns = self._input_column_count()
        for index, row in enumerate(data):
            item = self.InsertItem(index, str(row[0]))
            for column in range(1, columns):
                self.SetItem(item, column, str(row[column]))
            if colors is not None:
                color = colors[index]
                color = wx.Colour(*(int(round(channel * 255)) for channel in color[:3]), alpha=255)
                self.SetItemBackgroundColour(item, col=color)

    def get_list(self):
        columns = range(self.GetColumnCount())
        return [[float(self.GetItem(row, col=column).GetText()) for column in columns]
                for row in range(self.GetItemCount())]

    def _input_column_count(self):
        return (4 if self.imflag >= 1 else 2) + self._assigned_charge


class ManualListCrtl(_SelectionListCtrl):
    _assigned_charge = True


class SmashListCrtl(_SelectionListCtrl):
    pass


class _SelectionListCtrlPanel(wx.Panel):
    def __init__(self, parent, imflag=0):
        """
        Create the editable list panel. Binds right click options.
        :param parent: Parent window or panel.
        :param imflag: Whether it should be IM-MS mode (1) or just MS (0).
        :return: None
        """
        wx.Panel.__init__(self, parent, -1, style=wx.WANTS_CHARS)
        sizer = wx.BoxSizer(wx.VERTICAL)
        self.list = self._list_type(self, wx.NewIdRef(), size=(300 + 100 * np.amin([imflag, 1]), 150),
                                    style=wx.LC_REPORT, imflag=imflag)
        self.Bind(wx.EVT_LIST_ITEM_RIGHT_CLICK, self.on_right_click, self.list)
        sizer.Add(self.list, 1, wx.EXPAND)
        self.SetSizer(sizer)
        self.SetAutoLayout(True)
        self.selection = []
        self.popupID1 = wx.NewIdRef()
        self.Bind(wx.EVT_MENU, self.on_popup_one, id=self.popupID1)

    def on_right_click(self, e=None):
        """
        Open right click menu.
        :param e: Unused event
        :return: None
        """
        if hasattr(self, "popupID1"):
            menu = wx.Menu()
            menu.Append(self.popupID1, "Delete")
            self.PopupMenu(menu)
            menu.Destroy()

    def on_popup_one(self, e=None):
        """
        Delete the selected items.
        :param e: Unused event
        :return: None
        """
        # Delete
        item = self.list.GetFirstSelected()
        num = self.list.GetSelectedItemCount()
        self.selection = []
        self.selection.append(item)
        for i in range(1, num):
            item = self.list.GetNextSelected(item)
            self.selection.append(item)
        for i in range(0, num):
            self.list.DeleteItem(self.selection[num - i - 1])


class ManualListCtrlPanel(_SelectionListCtrlPanel):
    _list_type = ManualListCrtl


class SmashListCtrlPanel(_SelectionListCtrlPanel):
    _list_type = SmashListCrtl


class _SelectionDialog(wx.Dialog):
    _cd_axis_label = "Arrival Time (ms)"
    _require_plot_data = False
    _reset_plot_zoom = False

    def __init__(self, *args, **kwargs):
        """
        Create the initial dialog.
        :param args: Passed to wx.Dialog
        :param kwargs: Passed to wx.Dialog
        :return: None
        """
        wx.Dialog.__init__(self, style=wx.DEFAULT_DIALOG_STYLE | wx.RESIZE_BORDER, *args, **kwargs)
        self.SetTitle(self._title)
        self.config = None
        self.data = []
        self.plot1 = None
        self.masslistbox = None
        self.tdflag = 0

    def initiate_dialog(self, config, data):
        """
        Initiate the dialog window, lay everything out, and plot the intial results
        :param config: UniDecConfig object
        :param data: Data to plot (either MS or IM-MS)
        :return: None
        """
        self.data = data

        if config.imflag == 1:
            self.tdflag = 1
        elif config.cdmsflag == 1:
            self.tdflag = 2
        else:
            self.tdflag = 0

        self.SetSize((700 + np.amin([self.tdflag, 1]) * 50, 650))
        self.config = config

        panel = wx.Panel(self)

        vbox = wx.BoxSizer(wx.VERTICAL)

        size = (7, 4)
        vbox2 = wx.BoxSizer(wx.VERTICAL)
        if self.tdflag == 0:
            self.plot1 = PlottingWindow.Plot1d(panel, figsize=size)
        else:
            self.plot1 = PlottingWindow.Plot2d(panel, figsize=size)

        vbox2.Add(self.plot1, 0, wx.EXPAND)

        hbox = wx.BoxSizer(wx.HORIZONTAL)
        sb = wx.StaticBox(panel, label=self._actions_label)
        sbs = wx.StaticBoxSizer(sb, orient=wx.VERTICAL)

        importbutton = wx.Button(sb, label="Import from File")
        self.Bind(wx.EVT_BUTTON, self.on_import, importbutton)

        clearbutt = wx.Button(sb, label="Clear List")
        self.Bind(wx.EVT_BUTTON, self.on_clear, clearbutt)

        addbutton = wx.Button(sb, label="Manual Add Species")
        self.Bind(wx.EVT_BUTTON, self.on_add, addbutton)

        addbutton2 = wx.Button(sb, label="Add from Plot Zoom Range")
        self.Bind(wx.EVT_BUTTON, self.on_add_from_plot, addbutton2)

        plotbutton = wx.Button(sb, label="Plot Manual Assignments")
        self.Bind(wx.EVT_BUTTON, self.on_plot, plotbutton)

        sbs.Add(importbutton, 0, wx.EXPAND)
        sbs.Add(addbutton, 0, wx.EXPAND)
        sbs.Add(addbutton2, 0, wx.EXPAND)
        sbs.Add(clearbutt, 0, wx.EXPAND)
        sbs.Add(plotbutton, 0, wx.EXPAND)
        hbox.Add(sbs)

        sb2 = wx.StaticBox(panel, label=self._list_label)
        sbs2 = wx.StaticBoxSizer(sb2, orient=wx.VERTICAL)
        self.masslistbox = self._list_panel(sb2, imflag=self.tdflag)
        sbs2.Add(self.masslistbox)
        hbox.Add(sbs2)
        vbox2.Add(hbox, 1)
        panel.SetSizer(vbox2)

        hboxend = wx.BoxSizer(wx.HORIZONTAL)
        okbutton = wx.Button(self, label='Ok')
        closebutton = wx.Button(self, label='Cancel')
        hboxend.Add(okbutton)
        hboxend.Add(closebutton, flag=wx.LEFT, border=5)

        vbox.Add(panel, proportion=1, flag=wx.ALL | wx.EXPAND, border=5)
        vbox.Add(hboxend, flag=wx.ALIGN_CENTER | wx.TOP | wx.BOTTOM, border=10)

        self.SetSizer(vbox)

        okbutton.Bind(wx.EVT_BUTTON, self.on_close)
        closebutton.Bind(wx.EVT_BUTTON, self.on_close_cancel)
        self.Bind(wx.EVT_CLOSE, self.on_close_cancel)

        self.masslistbox.list.populate(getattr(config, self._config_field))
        if not self._require_plot_data or (data is not None and len(data) > 1):
            self.on_plot(0)
        self.CenterOnParent()

    def on_close(self, e):
        rows = self.masslistbox.list.get_list()
        if not ud.isempty(rows):
            rows = self._nonzero_ranges(rows)
        setattr(self.config, self._config_field, rows if len(rows) > 0 else [])
        self.Destroy()
        self.EndModal(wx.ID_OK)

    @staticmethod
    def _nonzero_ranges(rows):
        ranges = np.asarray(rows)
        return ranges[np.any(ranges != 0, axis=1)]

    def on_close_cancel(self, e):
        """
        Close the dialog without updating the configuration.
        :param e: Unused event
        :return: None
        """
        self.Destroy()
        self.EndModal(wx.ID_CANCEL)

    def on_clear(self, e):
        """
        Clear the listctrl.
        :param e: Unused event
        :return: None
        """
        self.masslistbox.list.clear()

    def on_add(self, e):
        """
        Add a new blank line to the listctrl.
        :param e: Unused event
        :return: None
        """
        self.masslistbox.list.add_line()

    def on_add_from_plot(self, e):
        """
        Add the current plot bounds as a range.
        :param e: Unused event
        :return: None
        """
        x0, x1 = self.plot1.subplot1.get_xlim()
        xwin = (x1 - x0) / 2.
        if self.tdflag == 0:
            line = [x0 + xwin, xwin, 0, 0]
        else:
            y0, y1 = self.plot1.subplot1.get_ylim()
            ywin = (y1 - y0) / 2.
            line = [x0 + xwin, xwin, y0 + ywin, ywin]
        self.masslistbox.list.add_line(line=line)

    def on_plot(self, e):
        """
        Plot the selected ranges.
        :param e: Unused event
        :return: None
        """
        # Make initial plot
        if self.tdflag == 0:
            self.plot1.plotrefreshtop(self.data[:, 0], self.data[:, 1], "", "m/z (Th)", "Normalized Intensity", "Data",
                                      self.config)
        else:
            ylabel = self._cd_axis_label if self.tdflag == 2 else "Arrival Time (ms)"
            self.plot1.contourplot(self.data, self.config, xlab="m/z (Th)", ylab=ylabel, title="")

        ranges = self.masslistbox.list.get_list()
        if not ud.isempty(ranges):
            ranges = self._nonzero_ranges(ranges)
            colormap = mpl.colormaps['rainbow'].resampled(len(ranges))
            xcolors = colormap(np.arange(len(ranges)))
            if self.tdflag == 1:
                # Try to correct for overlapping regions in IM-MS.
                try:
                    if detectoverlap(ranges):
                        ranges = correctassignments(ranges, np.unique(self.data[:, 0]),
                                                    np.unique(self.data[:, 1]))
                except Exception as e:
                    print("Error with overlapping assignments. Try making sure regions don't intersect.", e)
            # Plot the appropriate regions on the plot.
            for i, l in enumerate(ranges):
                if self.tdflag == 0:
                    y0 = np.amin(self.data[:, 1])
                    ywidth = np.amax(self.data[:, 1]) - y0
                else:
                    y0 = l[2] - l[3]
                    ywidth = l[3] * 2.
                self.plot1.subplot1.add_patch(
                    Rectangle((l[0] - l[1], y0), l[1] * 2., ywidth, alpha=0.5, facecolor=xcolors[i], edgecolor='black',
                              fill=True))
            self.plot1.repaint(resetzoom=self._reset_plot_zoom)
            # Refill the list with the corrected values
            self.masslistbox.list.populate(ranges, colors=xcolors)

    def on_import(self, e):
        import_file_name = FileDialogs.open_file_dialog("Open File", file_types="*.*")
        if import_file_name is None:
            return
        rows = np.loadtxt(import_file_name)
        columns = self.masslistbox.list.GetColumnCount()
        if rows.shape == (columns,):
            rows = [rows]
        if len(rows[0]) == columns:
            self.masslistbox.list.populate(rows)


class ManualSelection(_SelectionDialog):
    _title = "Manually Assign Masses"
    _actions_label = "Manually Set Masses"
    _list_label = "Manual List"
    _list_panel = ManualListCtrlPanel
    _config_field = "manuallist"


class SmashSelection(_SelectionDialog):
    _title = "Select Noise Peaks to Smash"
    _actions_label = "Define Smash Range"
    _list_label = "Smash List"
    _list_panel = SmashListCtrlPanel
    _config_field = "smashlist"
    _cd_axis_label = "Charge"
    _require_plot_data = True
    _reset_plot_zoom = True


if __name__ == "__main__":
    path = "C:\\Python\\UniDec3\\unidec\\bin\\Example Data\\CDMS\\GroEL_CDMS_1.RAW"
    from unidec.modules import CDEng

    eng = CDEng.UniDecCD()
    eng.open_file(path)
    eng.process_data()
    eng.config.discreteplot = 1
    # eng.config.cdmsflag = 1
    # Launch SmashSelection
    app = wx.App(False)
    frame = SmashSelection(None)
    frame.initiate_dialog(eng.config, eng.data.data3)
    frame.ShowModal()
    app.MainLoop()
