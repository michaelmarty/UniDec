"""Table of files for the Waters import wizard."""

from unidec.modules.gui_elements.import_wizard import WizardGrid as WizardGridBase
from unidec.modules.waters_import_wizard import TagTypes as tt


class WizardGrid(WizardGridBase):
    def __init__(self, parent, link, grid_size=(0, 14), labels=0):
        self.col_header = { 0  : ['Filename',
                                  #'Sample','Description',
                                  'Pusher', 'Drift Voltage',
                                  'Collision Voltage', 'Drift Pressure',
                                  'Drift Temperature', 'Atom',
                                  'm/z Start', 'm/z End', 'm/z Bin Size', 'Function',
                                  'Scan Start', 'Scan End', 'Full Path'],
                            1 :  ['Filename',
                                  #'Sample','Description',
                                  'Pusher', 'Calibration 1', 'Calibration 2', 'EDC',
                                  'Collision Voltage', 'Atom', 'm/z Start', 'm/z End', 'm/z Bin Size', 'Function',
                                  'Scan Start', 'Scan End', 'Full Path'],
                            2 :  ['Filename',
                                  #'Sample','Description',
                                  'Collision Voltage', 'm/z Start', 'm/z End', 'm/z Bin Size','Function',
                                  'Scan Start', 'Scan End', 'Full Path','','','','',''],
                            3: ['Filename',
                                # 'Sample','Description',
                                'Collision Voltage', 'm/z Start', 'm/z End', 'm/z Bin Size', 'Function',
                                'Time Start', 'Time End', 'Full Path', '', '', '', '', '']
                          }
        self.col_conv = { 'linear' : { tt.FILE_NAME: 0,
                                       #tt.SAMPLE: 1,
                                       #tt.DESCRIPTION: 2,
                                       tt.PUSHER: 1,
                                       tt.DRIFT_V: 2,
                                       tt.COLLISION_V: 3,
                                       tt.DRIFT_PRESSURE: 4,
                                       tt.TEMP: 5,
                                       tt.ATOM:6,
                                       tt.START: 7,
                                       tt.END: 8 ,
                                       tt.BIN: 9 ,
                                       tt.FUNCTION: 10,
                                       tt.SCAN_START: 11,
                                       tt.SCAN_END: 12,
                                       tt.FILE_PATH: 13},
                          't-wave' : { tt.FILE_NAME: 0,
                                       #tt.SAMPLE: 1,
                                       #tt.DESCRIPTION: 2,
                                       tt.PUSHER: 1,
                                       tt.TCAL1: 2,
                                       tt.TCAL2: 3,
                                       tt.EDC: 4,
                                       tt.COLLISION_V: 5,
                                       tt.ATOM: 6,
                                       tt.START: 7,
                                       tt.END: 8,
                                       tt.BIN: 9 ,
                                       tt.FUNCTION: 10,
                                       tt.SCAN_START: 11,
                                       tt.SCAN_END: 12,
                                       tt.FILE_PATH: 13},
                          'ms' : { tt.FILE_NAME: 0,
                                       #tt.SAMPLE: 1,
                                       #tt.DESCRIPTION: 2,
                                       tt.COLLISION_V: 1,
                                       tt.START: 2,
                                       tt.END: 3,
                                       tt.BIN: 4 ,
                                       tt.FUNCTION: 5,
                                       tt.SCAN_START: 6,
                                       tt.SCAN_END: 7,
                                       tt.FILE_PATH: 8},
                          'ms times': {tt.FILE_NAME: 0,
                                 # tt.SAMPLE: 1,
                                 # tt.DESCRIPTION: 2,
                                 tt.COLLISION_V: 1,
                                 tt.START: 2,
                                 tt.END: 3,
                                 tt.BIN: 4,
                                 tt.FUNCTION: 5,
                                 tt.TIME_START: 6,
                                 tt.TIME_END: 7,
                                 tt.FILE_PATH: 8}
                          }

        super().__init__(parent, link, grid_size, labels)

    def EvtDriftType(self, evt=None, n=None):
        if n is None:
            self.set_labels(evt.GetInt())
        else:
            self.set_labels(n)
        self.ClearGrid()

    def dataset_columns(self, out):
        mode = out[tt.TYPE]
        if mode == 'linear':
            return self.col_conv['linear']
        if mode.lower() in ('ms', 'ms times'):
            return self.col_conv[mode.lower()]
        return self.col_conv['t-wave']

    def fill_down(self, evt):
        value = self.GetCellValue(self.row, self.col)
        print(f"Filling down column {self.col} starting at row {self.row} with value {value}")
        super().fill_down(evt)
