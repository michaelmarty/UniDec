"""MetaUniDec import wizard window."""

import csv
import os
import multiprocessing
import wx
from unidec.metaunidec.meta_import_wizard import meta_data_importer, meta_import_wizard_grid, \
    meta_import_wizard_treectrl
from unidec.modules.gui_elements.import_wizard import ImportWizardFrame
from unidec.modules.isolated_packages import FileDialogs
from unidec.ImportWizard import ImportWizard as IW
from unidec.modules.gui_elements.help_menu import append_help_menu


class ImportWizard(ImportWizardFrame):
    wizard_title = 'HDF5 File Import Wizard'
    mode_label = "Mode"
    mode_choices = ['Time', 'Scans']
    mode_columns = 0
    default_mode = 0
    mode_tooltip = "How you want to parse data"
    description_size = (400, 300)
    grid_class = meta_import_wizard_grid.WizardGrid
    tree_class = meta_import_wizard_treectrl.TreeCtrlPanel

    def __init__(self, parent, dir=None):
        super().__init__(parent, size=(1000, 800))
        self.setup_frame()
        self.exedir = dir if dir is not None else os.path.dirname(os.path.abspath(__file__))

    def setup_frame(self):
        super().setup_frame()
        self.fill_text_box()
        self.SetFocus()
        self.Centre()

    def setup_menu(self):
        menubar = wx.MenuBar()
        self.file_set = wx.Menu()
        self.file_set.Append(wx.ID_OPEN, 'Open CSV')
        self.file_set.Append(wx.ID_SAVE, 'Save CSV')
        self.file_set.AppendSeparator()
        self.iw_menu = self.file_set.Append(wx.ID_ANY, "Waters Conversion Wizard")
        self.file_set.AppendSeparator()
        self.file_set.Append(wx.ID_CLOSE, 'Close')
        menubar.Append(self.file_set, '&File')
        append_help_menu(self, menubar)
        self.SetMenuBar(menubar)
        self.Bind(wx.EVT_MENU, self.import_file, id=wx.ID_OPEN)
        self.Bind(wx.EVT_MENU, self.export_file, id=wx.ID_SAVE)
        self.Bind(wx.EVT_MENU, self.on_conversion_wizard, self.iw_menu)

    def add_actions(self, panel, actions):
        actions.Add(wx.Button(panel, 8, 'Load All to HDF5'), 0, wx.TOP | wx.BOTTOM | wx.RIGHT, border=5)
        self.Bind(wx.EVT_BUTTON, self.auto, id=8)

    def on_conversion_wizard(self, evt=None):
        print("Launching Waters Converter Wizard")
        frame = IW(self)
        frame.Show()

    def add_file(self, evt):
        # scan through selected folders
        for item in self.tree.GetSelections():
            file_path = self.my_tree.tree.GetItemData(item)
            exp_type = self.mode_choices[self.rb.GetSelection()]
            output = meta_data_importer.parse_file(file_path, exp_type=exp_type, dir=self.exedir)
            print(output)
            if output is not None:
                self.my_grid.add_dataset(output)

    def auto(self, evt=None, file_path=None):
        if file_path is None:
            file_path = FileDialogs.save_file_dialog("Save File As", "*.hdf5")

        if file_path is not None:
            cols, data = self.my_grid.get_data()
            meta_data_importer.auto_from_wizard(data, file_path, self.rb.GetSelection())

    def import_file(self, evt=None, file_path=None):
        if file_path is None:
            file_path = FileDialogs.open_file_dialog("Open File", "*.csv")

        if file_path is None:
            return
        with open(file_path, newline="", encoding="utf-8-sig") as stream:
            reader = csv.reader(stream)
            header = next(reader, [])
            if len(header) < 2:
                return
            mode = int(header[1].strip().lower() == "scans")
            self.rb.SetSelection(mode)
            self.my_grid.EvtDriftType(mode)
            next(reader, None)
            self.my_grid.load_data(row for row in reader if row)

    def export_file(self, evt):
        """
        Export import file for later import
        """
        file_path = FileDialogs.save_file_dialog(message="Save Import CSV File", file_types="CSV (*.csv)|*.csv")
        if file_path is None or self.my_grid.next_free_row() == 0:
            return
        if not file_path.lower().endswith(".csv"):
            file_path += "_import.csv"
        cols, data = self.my_grid.get_data()
        with open(file_path, "w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(["MetaUniDec Import Wizard", self.mode_choices[self.rb.GetSelection()], ""])
            writer.writerow(cols.values())
            writer.writerows([*row, ""] for row in data)
        return file_path

    def fill_text_box(self):
        self.desc.SetValue("First, select the directory. "
                           "Second, select the desired files. Third, you can set the Variable 1 and 2 metadata. "
                           "Fourth, you can select specific time or scans. "
                           "If you leave both as None, it will take all scans/times and sum them into a single spectrum. "
                           "Note: extraction of specific scans/times is only supported for Thermo RAW and mzML files. "
                           "However, opening of full files is supported for text files and Waters RAW files as well. "
                           "If you need to convert Waters files to text, use the File>Waters Conversion Wizard tool. "
                           "\n\nAfter you have entered all of the files and parameters, you can save the table as a CSV file, "
                           "which will allow you to load the same parameters again. You can also generate the CSV in Excel and import it. "
                           "Right clicking a cell will allow you to apply it to all rows. "
                           "\n\nWhen everything is ready, click Load All to HDF5 to convert. "
                           "The HDF5 file can then be opened directly in MetaUniDec."
                           )

if __name__ == '__main__':
    multiprocessing.freeze_support()
    app = wx.App(False)
    frame = ImportWizard(None)

    #frame.folder_path.SetValue("C:\\Python\\unidec\\TestSpectra")
    #frame.my_tree.populate_tree()
    # frame.import_file(file_path="C:\\Python\\unidec\\TestSpectra\\test2.csv")
    # frame.auto(file_path="C:\\Python\\unidec\\TestSpectra\\test_out2.hdf5")
    frame.Show()
    app.MainLoop()
