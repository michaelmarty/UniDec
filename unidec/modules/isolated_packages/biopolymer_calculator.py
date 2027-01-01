"""Dialog for calculating masses from biopolymer sequences."""

import wx
from unidec.modules.biopolymertools import calc_dna_mass, calc_pep_mass, calc_rna_mass


class BiopolymerFrame(wx.Dialog):
    def __init__(self, parent):
        wx.Dialog.__init__(self, parent, title="Biopolymer Calculator", size=(500, 500))  # ,size=(-1,-1))
        self.seq = None
        self.parent = parent
        self.mass = ""
        self.type = 0  # Protein/Peptide = 0, RNA = 1, DNA = 2
        self.typerna = 1  # fivend parameter

        self.panel = wx.Panel(self)

        self.ctltype = wx.RadioBox(self.panel, label="Type", choices=["Protein/Peptide", "RNA", "ssDNA", "dsDNA"])
        self.ctltyperna = wx.RadioBox(self.panel, label="RNA or DNA 5' End", choices=["-OH", "MonoP", "TriP"])
        self.ctltype.SetSelection(self.type)
        self.ctltyperna.SetSelection(self.typerna)

        self.ctlseq = wx.TextCtrl(self.panel, value="", size=(450, 200), style=wx.TE_MULTILINE | wx.TE_CHARWRAP)
        self.ctlmass = wx.TextCtrl(self.panel, value="", )

        self.calcbutton = wx.Button(self.panel, -1, "Calculate", size=(450, 25))
        self.Bind(wx.EVT_BUTTON, self.calculate, self.calcbutton)
        self.Bind(wx.EVT_CLOSE, self.on_close_cancel)

        self.sizer = wx.BoxSizer(wx.VERTICAL)

        self.sizer.Add(self.ctltype, 0)
        self.sizer.Add(self.ctltyperna, 0)

        self.sizer.Add(wx.StaticText(self.panel, label="  Sequence: "))
        self.sizer.Add(self.ctlseq, 0, flag=wx.ALIGN_CENTER_HORIZONTAL)

        self.sizer.Add(self.calcbutton, 0, flag=wx.ALIGN_CENTER_HORIZONTAL)

        self.sizer.Add(wx.StaticText(self.panel, label="\nCalculated Mass (Da): "))
        self.sizer.Add(self.ctlmass, 0)

        hboxend = wx.BoxSizer(wx.HORIZONTAL)
        okbutton = wx.Button(self.panel, label='Ok')
        closebutton = wx.Button(self.panel, label='Cancel')
        okbutton.Bind(wx.EVT_BUTTON, self.close_ok)
        closebutton.Bind(wx.EVT_BUTTON, self.on_close_cancel)

        hboxend.Add(okbutton)
        hboxend.Add(closebutton, flag=wx.LEFT, border=5)

        self.sizer.Add(hboxend, flag=wx.ALIGN_CENTER | wx.TOP | wx.BOTTOM, border=10)

        self.panel.SetSizer(self.sizer)
        self.panel.Fit()

    def calculate(self, e=0):
        self.seq = self.ctlseq.GetValue()
        self.type = self.ctltype.GetSelection()
        self.typerna = self.ctltyperna.GetSelection()

        fiveend = ("OH", "MP", "TP")[self.typerna]

        if self.type == 0:
            self.mass = calc_pep_mass(self.seq)
        elif self.type == 1:
            self.mass = calc_rna_mass(self.seq, fiveend=fiveend)
        elif self.type == 2:
            self.mass = calc_dna_mass(self.seq, fiveend=fiveend)
        else:
            self.mass = 2 * calc_dna_mass(self.seq, fiveend=fiveend)
        print("Mass:", self.mass)
        self.ctlmass.SetValue(str(self.mass))

    def close_ok(self, e=None):
        if self.IsModal():
            # The mass and oligomer tables use zero to accept the calculated value.
            self.EndModal(0)
        else:
            self.Destroy()

    def on_close_cancel(self, e):
        """
        Close the dialog but do not modify any of the values.
        :param e: Unused event
        :return: None
        """
        if self.IsModal():
            self.EndModal(wx.ID_CANCEL)
        else:
            self.Destroy()


if __name__ == "__main__":
    app = wx.App()
    panel = BiopolymerFrame(None)
    panel.Show()
    app.MainLoop()
