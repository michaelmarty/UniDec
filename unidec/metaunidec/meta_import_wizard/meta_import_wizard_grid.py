from unidec.metaunidec.meta_import_wizard import MetaTagTypes as tt
from unidec.modules.gui_elements.import_wizard import WizardGrid as WizardGridBase


class WizardGrid(WizardGridBase):
    def __init__(self, parent, link, grid_size=(0, 6), labels=0):
        self.col_header = {0: ['File Name', 'Variable 1', 'Variable 2',
                               'Time Start', 'Time End',
                               'Full Path'],
                           1: ['File Name', 'Variable 1', 'Variable 2',
                               'Scan Start', 'Scan End',
                               'Full Path'],
                           }
        self.col_conv = {'Time': {tt.FILE_NAME: 0,
                                  tt.V1: 1,
                                  tt.V2: 2,
                                  tt.TIME_START: 3,
                                  tt.TIME_END: 4,
                                  tt.FILE_PATH: 5
                                  },
                         'Scans': {tt.FILE_NAME: 0,
                                   tt.V1: 1,
                                   tt.V2: 2,
                                   tt.SCAN_START: 3,
                                   tt.SCAN_END: 4,
                                   tt.FILE_PATH: 5},
                         }

        super().__init__(parent, link, grid_size, labels)

    def EvtDriftType(self, evt):
        try:
            self.set_labels(evt.GetInt())
        except:
            self.set_labels(evt)
        self.ClearGrid()

    def dataset_columns(self, out):
        return self.col_conv[out[tt.TYPE].capitalize()]

    def should_fill_cell(self, row):
        current_value = self.GetCellValue(row, self.col)
        return current_value == 'None' or not current_value.strip()

    def get_data(self, e=None):
        import_data = []
        max_index = self.next_free_row()
        if max_index > 0:
            index = -1
            while True:
                cols = self.column_labels()
                index += 1
                if index == max_index:
                    break

                tmp = []
                for c in cols:
                    tmp.append(self.GetCellValue(index, c))
                import_data.append(tmp)
        return cols, import_data

    def load_data(self, array):
        for i, a in enumerate(array):
            index = self.next_free_row()
            if index is not None:
                for j, l in enumerate(a[:self.GetNumberCols()]):
                    self.SetCellValue(index, j, str(l))
        self.AutoSizeColumns()
