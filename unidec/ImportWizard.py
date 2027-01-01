"""Import wizard for converting batches of Waters raw data to text files."""

import os
import multiprocessing
import wx

from unidec.modules.waters_import_wizard import import_wizard_treectrl
from unidec.modules.waters_import_wizard import import_wizard_grid, data_importer
from unidec.modules.gui_elements.import_wizard import ImportWizardFrame
from unidec.modules.isolated_packages import FileDialogs
from unidec.modules.gui_elements.help_menu import append_help_menu


class ImportWizard(ImportWizardFrame):
    wizard_title = 'Data Conversion Wizard - By Tim Allison with mods from MTM'
    mode_label = "Type of Drift Cell"
    mode_choices = ['Linear', 'T-wave', 'MS Only (Scans)', 'MS Only (Times)']
    mode_columns = 3
    default_mode = 2
    mode_tooltip = "Select type of drift cell in your ion mobility mass spectrometer"
    description_size = (600, 300)
    grid_class = import_wizard_grid.WizardGrid
    tree_class = import_wizard_treectrl.TreeCtrlPanel

    def __init__(self, parent, dir=None):
        super().__init__(parent, size=(1000, 900))
        self.setup_frame()
        self.exedir = dir if dir is not None else os.path.dirname(os.path.abspath(__file__))

    def setup_frame(self):
        super().setup_frame()
        self.SetDropTarget(FileDropTarget(self))
        self.SetFocus()
        self.Centre()

    def setup_menu(self):
        menubar = wx.MenuBar()
        self.file_set = wx.Menu()
        self.file_set.Append(wx.ID_CLOSE, 'Close')
        menubar.Append(self.file_set, '&File')
        append_help_menu(self, menubar)
        self.SetMenuBar(menubar)

    def add_actions(self, panel, actions):
        actions.Add(wx.Button(panel, 7, 'Export Grid'), 0, wx.TOP | wx.BOTTOM | wx.RIGHT, border=5)
        actions.Add(wx.Button(panel, 8, 'Convert Raw to Txt'), 0, wx.TOP | wx.BOTTOM | wx.RIGHT, border=5)
        self.Bind(wx.EVT_BUTTON, self.export_file, id=7)
        self.Bind(wx.EVT_BUTTON, self.export_then_load, id=8)

    def add_file(self, evt):
        # scan through selected folders
        for item in self.tree.GetSelections():
            file_path = self.my_tree.tree.GetItemData(item)
            sel = self.rb.GetSelection()
            if sel == 0:
                exp_type = 'linear'
            elif sel == 2:
                exp_type = "ms"
            elif sel == 3:
                exp_type = "ms times"
            else:
                exp_type = 't-wave'

            output = data_importer.parse_file(file_path, exp_type=exp_type, directory=self.exedir)
            if output is not None:
                self.my_grid.add_dataset(output)

    def export_then_load(self, evt):
        """ save file then load it """

        import_data = []
        if self.rb.GetSelection() == 0:
            import_data.append("ionMS import wizard,Linear,")
        elif self.rb.GetSelection() == 1:
            import_data.append("ionMS import wizard,T-wave,")
        elif self.rb.GetSelection() == 2:
            import_data.append("ionMS import wizard,MS,")
        elif self.rb.GetSelection() == 3:
            import_data.append("ionMS import wizard,MS times,")
        else:
            print("No valid drift tube selected")

        # this really needs to be factorised

        max_index = self.my_grid.next_free_row()
        if max_index > 0:
            index = -1
            while True:
                cols = self.my_grid.column_labels()
                index += 1
                if index == max_index:
                    break

                if index == 0:
                    # write column labels
                    tmp = ''
                    for c in cols:
                        tmp += '%s,' % cols[c]
                    import_data.append(tmp[:-1])

                # write out user import list
                tmp = ''
                for c in cols:
                    tmp += '%s,' % self.my_grid.GetCellValue(index, c)
                import_data.append(tmp[:-1])

        #self.Close()
        self.auto(evt=None, filtered_lines=import_data)
        print("Data Conversion Done")
        # self.Close()

    def auto(self, evt, file_path=None, filtered_lines=None):
        if file_path is None and (filtered_lines is None or len(filtered_lines) <= 2):
            file_path = FileDialogs.open_file_dialog("Open File", "*.csv")
            if file_path is None:
                return

        if file_path is not None:
            filtered_lines = []
            # read in the comma-delimited import file
            f = open(file_path, 'r')
            lines = f.readlines()
            f.close()

            # strip lines beginning with # so can comment out lines
            # strip blank lines
            for line in lines:
                if line.strip() == '' or line[0] == '#':
                    continue

                filtered_lines.append(line)

        data_importer.auto_from_wizard(filtered_lines, self.exedir)


    def export_file(self, evt):
        """
        Export import file for later import
        """
        file_path = FileDialogs.save_file_dialog(message="Save Import CSV File", file_types="CSV (*.csv)|*.csv")
        max_index = self.my_grid.next_free_row()
        if file_path is not None and max_index > 0:
            if file_path[-17:] != '_ionMS_import.csv' and file_path[-4:] != '.csv':
                file_path += '_ionMS_import.csv'

            f = open(file_path, 'w')
            # get im type
            if self.rb.GetSelection() == 0:
                f.writelines('ionMS import wizard,Linear,\n')
            elif self.rb.GetSelection() == 2:
                f.writelines("ionMS import wizard,MS,\n")
            elif self.rb.GetSelection() == 3:
                f.writelines("ionMS import wizard,MS Times,\n")
            else:
                f.writelines('ionMS import wizard,T-wave,\n')

            index = -1
            while True:
                # get column labels
                cols = self.my_grid.column_labels()

                index += 1
                if index == max_index:
                    break

                if index == 0:
                    # write column labels
                    tmp = ''
                    for c in cols:
                        tmp += '%s,' % cols[c]

                    f.writelines(tmp[:-1] + '\n')

                # write out user import list
                tmp = ''
                for c in cols:
                    tmp += '%s,' % self.my_grid.GetCellValue(index, c)

                f.writelines(tmp[:-1] + '\n')

            # don't forget to close the file
            f.close()

            return file_path  # + '_ionMS_import.csv'

    def load_file(self, path):
        """
        Load file from export file
        """
        f = open(path, 'r')
        lines = f.readlines()
        f.close()

        # From line 1, get whether it should be linear, t-wave, ms, or ms times
        if len(lines) < 2:
            return
        header = lines[0].strip().split(',')
        if header[0] == 'ionMS import wizard' and len(header) > 1:
            selection = {"linear": 0, "t-wave": 1, "ms": 2, "ms times": 3}.get(header[1].strip().lower())
            if selection is not None:
                self.rb.SetSelection(selection)

        # From line 2, get column labels and set in grid
        cols = lines[1].strip().split(',')
        for col, value in enumerate(cols):
            self.my_grid.SetColLabelValue(col, value)

        # From line 3 onwards, get data and add to grid
        for line in lines[2:]:
            if line.strip() == '' or line[0] == '#':
                continue
            values = line.strip().split(',')
            index = self.my_grid.next_free_row()
            for col, value in enumerate(values):
                self.my_grid.SetCellValue(index, col, value)


# Set up drag and drop
class FileDropTarget(wx.FileDropTarget):
    def __init__(self, window):
        super().__init__()
        self.window = window

    def OnDropFiles(self, x, y, filenames):
        for file in filenames:
            if os.path.isfile(file):
                self.window.load_file(file)
            elif os.path.isdir(file):
                self.window.folder_path.SetValue(file)
                self.window.my_tree.populate_tree()
        return True


if __name__ == '__main__':
    multiprocessing.freeze_support()
    app = wx.App(False)
    frame = ImportWizard(None)
    frame.Show()
    path = r"C:\Data\DataTypeCollection\ImportWizardTest.csv"
    frame.load_file(path)
    app.MainLoop()


