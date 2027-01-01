"""Shared wx controls for the Waters and MetaUniDec import wizards."""

import os

import wx
import wx.grid
from natsort import natsorted

from unidec.modules.isolated_packages import FileDialogs


class TreeCtrlPanel(wx.Panel):
    include_files = False

    def __init__(self, parent, link, tree_class, tree_size):
        super().__init__(parent, style=wx.WANTS_CHARS)
        self.link = link
        self.path = None
        self.raw = None
        self.item = None
        self.tree = tree_class(self, wx.NewIdRef(), wx.DefaultPosition, tree_size,
                               wx.TR_DEFAULT_STYLE | wx.TR_MULTIPLE)

        icon_size = (16, 16)
        self.il = wx.ImageList(*icon_size)
        self.fldridx = self.il.Add(wx.ArtProvider.GetBitmap(wx.ART_FOLDER, wx.ART_OTHER, icon_size))
        self.fldropenidx = self.il.Add(wx.ArtProvider.GetBitmap(wx.ART_FILE_OPEN, wx.ART_OTHER, icon_size))
        self.fileidx = self.il.Add(wx.ArtProvider.GetBitmap(wx.ART_NORMAL_FILE, wx.ART_OTHER, icon_size))
        self.tree.SetImageList(self.il)

        self.Bind(wx.EVT_SIZE, self.OnSize)
        self.Bind(wx.EVT_TREE_SEL_CHANGED, self.on_selected_changed, self.tree)
        self.Bind(wx.EVT_TREE_ITEM_ACTIVATED, self.on_activate, self.tree)
        self.Bind(wx.EVT_TREE_ITEM_EXPANDED, self.on_item_expanded, self.tree)
        self.populate_tree()

    def populate_tree(self):
        path = self.link.folder_path.GetValue()
        if os.path.isdir(path) and path != self.path:
            self.path = path
            self.tree.DeleteAllItems()
            root = self.add_root(os.path.basename(path), path)
            self.add_children(root, path, 2)
            self.tree.Expand(root)

    def add_root(self, name, data=None):
        root = self.tree.AddRoot(name)
        self.tree.SetItemData(root, data)
        self.set_folder_icons(root)
        return root

    def set_folder_icons(self, item):
        self.tree.SetItemImage(item, self.fldridx, wx.TreeItemIcon_Normal)
        self.tree.SetItemImage(item, self.fldropenidx, wx.TreeItemIcon_Expanded)

    def add_children(self, parent, path, depth_limit=1):
        try:
            for name in natsorted(os.listdir(path)):
                if name.startswith(('.', '_')):
                    continue
                child_path = os.path.join(path, name)
                if os.path.isdir(child_path):
                    child = self.tree.AppendItem(parent, name, data=child_path)
                    self.set_folder_icons(child)
                    if depth_limit > 0:
                        self.add_children(child, child_path, depth_limit - 1)
                elif self.include_files and os.path.isfile(child_path):
                    self.tree.AppendItem(parent, name, image=self.fileidx, data=child_path)
        except OSError:
            pass

    def raw_file_info(self, path):
        if '.raw' not in path:
            self.link.desc.Clear()
        elif path != self.raw:
            self.raw = path
            self.link.desc.Clear()
            self.link.desc.SetValue(self.raw_description(path))

    def OnSize(self, event):
        width, height = self.GetClientSize()
        self.tree.SetSize(0, 0, width, height)

    def on_selected_changed(self, event):
        self.item = event.GetItem()
        if self.item:
            self.raw_file_info(self.tree.GetItemData(self.item))
        event.Skip()

    def on_activate(self, event):
        if self.item:
            if self.tree.IsExpanded(self.item):
                self.tree.CollapseAllChildren(self.item)
            else:
                self.reload_children()
                self.tree.Expand(self.item)

    def on_item_expanded(self, event):
        self.item = event.GetItem()
        if self.item:
            self.reload_children()

    def reload_children(self):
        self.tree.DeleteChildren(self.item)
        self.add_children(self.item, self.tree.GetItemData(self.item), 1)


class WizardGrid(wx.grid.Grid):
    def __init__(self, parent, link, grid_size, labels):
        super().__init__(parent)
        self.CreateGrid(*grid_size)
        self.link = link
        self.Bind(wx.grid.EVT_GRID_CELL_RIGHT_CLICK, self.showPopupMenu)
        self.set_labels(labels)
        self.AutoSizeColumns()

    def sneaky_resize(self, panel_width):
        last_col = self.GetNumberCols() - 1
        combined_width = sum(self.GetColSize(col) for col in range(1, last_col))
        min_size = panel_width - combined_width - wx.SYS_VSCROLL_X - 27
        self.SetColMinimalWidth(0, min_size)
        self.SetColSize(0, min_size)
        self.SetColMinimalWidth(last_col, 0)
        self.SetColSize(last_col, 0)
        self.SetMargins(-wx.SYS_VSCROLL_X, 0)
        self.ForceRefresh()

    def showPopupMenu(self, evt):
        self.row, self.col = evt.GetRow(), evt.GetCol()
        if not hasattr(self, "popupID1"):
            self.popupID1 = wx.NewIdRef()
        menu = wx.Menu()
        item = menu.Append(self.popupID1, "Fill Down")
        menu.Bind(wx.EVT_MENU, self.fill_down, item)
        try:
            self.PopupMenu(menu)
        finally:
            menu.Destroy()

    def set_labels(self, mode):
        for column, label in enumerate(self.col_header[mode]):
            self.SetColLabelValue(column, label)
        self.SetRowLabelSize(35)
        self.AutoSizeColumns()

    def clear_all(self, evt):
        self.ClearGrid()

    def add_dataset(self, out):
        index = self.next_free_row()
        for key, column in self.dataset_columns(out).items():
            self.SetCellValue(index, column, str(out[key]))
        self.AutoSizeColumns()

    def next_free_row(self, column=0):
        rows = self.GetNumberRows()
        for index in range(rows):
            if self.GetCellValue(index, column) == '':
                return index
        self.AppendRows()
        return rows

    def column_labels(self):
        return {column: self.GetColLabelValue(column) for column in range(self.GetNumberCols())}

    def fill_down(self, evt):
        value = self.GetCellValue(self.row, self.col)
        for row in range(self.row + 1, self.GetNumberRows()):
            if not self.GetCellValue(row, 0).strip():
                break
            if self.should_fill_cell(row):
                self.SetCellValue(row, self.col, value)

    def should_fill_cell(self, row):
        return True

    def remove_row(self, evt):
        rows = self.GetSelectedRows()
        if rows != []:
            print(rows)


class ImportWizardFrame(wx.Frame):
    def setup_frame(self):
        statusbar_log_silencer = wx.LogNull()
        self.CreateStatusBar()
        del statusbar_log_silencer
        self.SetTitle(self.wizard_title)

        panel = wx.Panel(self)
        self.setup_menu()
        path_box = wx.StaticBox(panel, label='Path to Data Folder')
        path_layout = wx.StaticBoxSizer(path_box, wx.VERTICAL)
        files_box = wx.StaticBox(panel, label='File(s) to Convert')
        files_layout = wx.StaticBoxSizer(files_box, wx.VERTICAL)

        self.rb = wx.RadioBox(panel, label=self.mode_label, choices=self.mode_choices,
                              majorDimension=self.mode_columns)
        self.rb.SetSelection(self.default_mode)
        self.rb.SetToolTip(self.mode_tooltip)
        self.folder_path = wx.TextCtrl(path_box, value=FileDialogs.default_dir, size=(450, -1))
        path_controls = wx.BoxSizer(wx.HORIZONTAL)
        path_controls.Add(self.folder_path, 0, wx.ALIGN_CENTER_VERTICAL | wx.LEFT, border=5)
        path_controls.Add(wx.Button(path_box, 10, 'Browse'), 0, wx.ALIGN_CENTER_VERTICAL | wx.LEFT, border=5)
        path_layout.Add(path_controls)
        mode_and_path = wx.BoxSizer(wx.HORIZONTAL)
        mode_and_path.Add(self.rb, 0, wx.ALL, border=5)
        mode_and_path.Add(path_layout, 0, wx.ALL, border=5)

        self.my_grid = self.grid_class(files_box, self, labels=self.default_mode)
        self.my_tree = self.tree_class(files_box, self)
        self.tree = self.my_tree.tree
        self.desc = wx.TextCtrl(files_box, size=self.description_size, style=wx.TE_MULTILINE)
        tree_and_description = wx.BoxSizer(wx.HORIZONTAL)
        tree_and_description.Add(self.my_tree)
        tree_and_description.Add(wx.StaticText(files_box))
        tree_and_description.Add(self.desc, wx.ALL, border=10)
        grid_buttons = wx.BoxSizer(wx.HORIZONTAL)
        grid_buttons.Add(wx.Button(files_box, 2, 'Add'), 0, wx.ALL, border=5)
        grid_buttons.Add(wx.Button(files_box, 4, 'Clear All'), 0, wx.TOP | wx.BOTTOM | wx.RIGHT, border=5)
        files_layout.Add(tree_and_description)
        files_layout.Add(grid_buttons)
        files_layout.Add(self.my_grid, 1, wx.EXPAND | wx.ALL, border=5)

        actions = wx.BoxSizer(wx.HORIZONTAL)
        self.add_actions(panel, actions)
        layout = wx.BoxSizer(wx.VERTICAL)
        layout.Add(mode_and_path, 0, wx.ALL)
        layout.Add(files_layout, 1, wx.ALL, border=5)
        layout.Add(actions, 0, wx.ALIGN_RIGHT | wx.ALL)

        self.Bind(wx.EVT_MENU, self.close, id=wx.ID_CLOSE)
        self.Bind(wx.EVT_RADIOBOX, self.my_grid.EvtDriftType, self.rb)
        self.Bind(wx.EVT_BUTTON, self.get_folder_path, id=10)
        self.Bind(wx.EVT_BUTTON, self.add_file, id=2)
        self.Bind(wx.EVT_BUTTON, self.my_grid.clear_all, id=4)
        self.folder_path.Bind(wx.EVT_KEY_UP, self.on_folder_path_change)
        panel.SetSizerAndFit(layout)

    def get_folder_path(self, evt):
        path = FileDialogs.open_dir_dialog()
        if path is not None:
            self.folder_path.SetValue(path)
            self.my_tree.populate_tree()

    def on_folder_path_change(self, evt):
        self.my_tree.populate_tree()

    def close(self, evt):
        self.Close()
