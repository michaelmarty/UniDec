"""Settings panel for the main UniDec window."""

import wx
import wx.lib.agw.foldpanelbar as fpb
from unidec.modules.gui_elements.fold_panels import add_section_content, caption_style
import os
import unidec.tools as ud
from unidec.modules import denoiser
import numpy as np
import time
import wx.lib.scrolledpanel as scrolled
from unidec.modules.gui_elements.parameter_controls import (
    NumericParameterCtrl, add_checkbox_control, add_choice_control, add_colormap_controls, add_dropdown_control,
    add_numeric_control, apply_adduct_polarity, save_parameter_controls,
)
from unidec.modules.unidec_parameters import IM_MZ_BINS, IM_TWAVE_GAS_MASS


class main_controls(wx.Panel):  # scrolled.ScrolledPanel):
    # noinspection PyMissingConstructor
    def __init__(self, parent, config, pres, panel, iconfile):
        super(wx.Panel, self).__init__(panel)
        # super(scrolled.ScrolledPanel, self).__init__(parent=panel, style=wx.ALL | wx.EXPAND)
        # self.SetAutoLayout(1)
        # self.SetupScrolling(scroll_x=False)

        self.parent = parent
        self.config = config
        self.pres = pres
        self.backgroundchoices = self.config.backgroundchoices
        self.psigsettings = [0, 1, 10, 100]
        self.betasettings = [0, 50, 500, 1000]
        self.update_flag = True
        self.controls = []
        self.calibration_controls = []

        # Get a few toolbar icons
        tsize = wx.Size(16, 16)
        try:
            self.open_bmp = wx.ArtProvider.GetBitmap(wx.ART_FILE_OPEN, wx.ART_TOOLBAR, tsize)
            self.next_bmp = wx.ArtProvider.GetBitmap(wx.ART_GO_FORWARD, wx.ART_TOOLBAR, tsize)
            self.report_bmp = wx.ArtProvider.GetBitmap(wx.ART_LIST_VIEW, wx.ART_TOOLBAR, tsize)
            self.A_bmp = wx.ArtProvider.GetBitmap(wx.ART_HELP_SETTINGS, wx.ART_TOOLBAR, tsize)
            try:
                self.ud_bmp = wx.Bitmap(wx.Image(iconfile).Rescale(tsize[0], tsize[1]))
            except Exception as ex:
                self.ud_bmp = wx.ArtProvider.GetBitmap(wx.ART_HELP_SETTINGS, wx.ART_TOOLBAR, tsize)
                print(ex)
        except Exception as ex:
            self.open_bmp = wx.NullBitmap
            self.next_bmp = wx.NullBitmap
            self.report_bmp = wx.NullBitmap
            self.A_bmp = wx.NullBitmap
            self.ud_bmp = wx.NullBitmap
            print(ex)

        # ..........................
        #
        # Sizers for Controls
        #
        # .............................
        sizercontrol = wx.BoxSizer(wx.VERTICAL)

        # Small Toolbar
        buttonsizer = wx.BoxSizer(wx.HORIZONTAL)
        bsize = wx.Size(54, 25)
        self.openbutton = wx.BitmapButton(self, -1, self.open_bmp, size=bsize)
        self.procbutton = wx.BitmapButton(self, -1, self.next_bmp, size=bsize)
        self.procbutton.SetBackgroundColour(wx.Colour(150, 150, 255))
        self.udbutton = wx.BitmapButton(self, -1, self.ud_bmp, size=bsize)
        self.udbutton.SetBackgroundColour(wx.Colour(255, 255, 150))
        self.ppbutton = wx.BitmapButton(self, -1, self.report_bmp, size=bsize)
        self.ppbutton.SetBackgroundColour(wx.Colour(255, 150, 150))
        self.autobutton = wx.Button(self, -1, "All", size=bsize)  # self.A_bmp
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_open, self.openbutton)
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_dataprep_button, self.procbutton)
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_unidec_button, self.udbutton)
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_pick_peaks, self.ppbutton)
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_auto, self.autobutton)
        buttons = [self.openbutton, self.procbutton, self.udbutton, self.ppbutton, self.autobutton]
        for button in buttons:
            buttonsizer.Add(button, 0, wx.EXPAND)
        sizercontrol.Add(buttonsizer, 0, wx.EXPAND)

        # Setting up main fold controls
        self.scrolledpanel = scrolled.ScrolledPanel(self, style=wx.ALL | wx.EXPAND)
        self.scrolledpanel.SetupScrolling()
        size1 = wx.Size(75, -1)
        self.foldpanels = fpb.FoldPanelBar(self.scrolledpanel, -1, size=(250, 1900), agwStyle=fpb.FPB_VERTICAL)
        bright = 150
        bright2 = 200
        style1 = caption_style((bright, bright, 255))
        style1b = caption_style((bright2, bright2, 255))
        style1c = caption_style((bright2, 255, bright2))
        style2 = caption_style((255, 255, bright))
        style2b = caption_style((255, 255, bright2))
        style3 = caption_style((255, bright, bright))
        style3b = caption_style((255, bright2, bright2))

        # Panel to set the data prep controls
        foldpanel1 = self.foldpanels.AddFoldPanel(caption="Data Processing", collapsed=False, cbstyle=style1)
        panel1 = wx.Panel(foldpanel1, -1)
        sizercontrol1 = wx.GridBagSizer(wx.VERTICAL)

        self.ctlminmz = NumericParameterCtrl(panel1, "minmz", wx.Size(50, -1))
        self.ctlmaxmz = NumericParameterCtrl(panel1, "maxmz", wx.Size(60, -1))
        mzrange = wx.BoxSizer(wx.HORIZONTAL)
        if self.config.imflag == 1:
            mzrange.Add(wx.StaticText(panel1, label="               "), 0, wx.ALIGN_CENTER_VERTICAL)
        mzrange.Add(wx.StaticText(panel1, label="m/z: "), 0, wx.ALIGN_CENTER_VERTICAL)
        mzrange.Add(self.ctlminmz)
        mzrange.Add(wx.StaticText(panel1, label=" to "), 0, wx.ALIGN_CENTER_VERTICAL)
        mzrange.Add(self.ctlmaxmz)
        mzrange.Add(wx.StaticText(panel1, label=" Th "), 0, wx.ALIGN_CENTER_VERTICAL)
        self.fullbutton = wx.Button(panel1, -1, "Full", size=wx.Size(40, 25))
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_full, self.fullbutton)
        mzrange.Add(self.fullbutton)
        i = 0
        sizercontrol1.Add(mzrange, (i, 0), span=(1, 5))
        i += 1

        if self.config.imflag == 1:
            self.ctlmindt = NumericParameterCtrl(panel1, "mindt", wx.Size(50, -1))
            self.ctlmaxdt = NumericParameterCtrl(panel1, "maxdt", wx.Size(60, -1))
            dtrange = wx.BoxSizer(wx.HORIZONTAL)
            dtrange.Add(wx.StaticText(panel1, label="Arrival Time Range: "), 0, wx.ALIGN_CENTER_VERTICAL)
            dtrange.Add(self.ctlmindt)
            dtrange.Add(wx.StaticText(panel1, label=" to "), 0, wx.ALIGN_CENTER_VERTICAL)
            dtrange.Add(self.ctlmaxdt)
            dtrange.Add(wx.StaticText(panel1, label=" ms "), 0, wx.ALIGN_CENTER_VERTICAL)
            sizercontrol1.Add(dtrange, (i, 0), span=(1, 5))
            i += 1

            self.imflag = 1
        else:
            self.imflag = 0

        # The UniDecPrep denoiser checkbox appears only when the denoiser is installed (UNIDEC_PREP_DIR).
        if self.config.imflag == 0 and denoiser.available():
            self.ctldenoiseflag = add_checkbox_control(self.controls, panel1, "denoiseflag",
                                                       "UniDecPrep Denoise (Experimental)")
            self.parent.Bind(wx.EVT_CHECKBOX, self.update_denoise_controls, self.ctldenoiseflag)
            sizercontrol1.Add(self.ctldenoiseflag, (i, 0), span=(1, 2), flag=wx.ALIGN_CENTER_VERTICAL)
            i += 1

        self.ctlbackcheck = wx.CheckBox(panel1, label="Use Background Subtraction", style=wx.CHK_3STATE)
        self.parent.Bind(wx.EVT_CHECKBOX, self.on_backcheck, self.ctlbackcheck)
        sizercontrol1.Add(self.ctlbackcheck, (i, 0), span=(1, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        # # Check box for whether to remove isotopes
        # self.ctlremoveisotopes = wx.Choice(panel1, -1, choices=["Off", "Pre", "Post", "Both"])
        # sizercontrol1.Add(self.ctlremoveisotopes, (i, 0), span=(1, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        # i += 1

        self.dataprepbutton = wx.Button(panel1, -1, "Process Data")
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_dataprep_button, self.dataprepbutton)
        sizercontrol1.Add(self.dataprepbutton, (i, 0), span=(1, 2), flag=wx.EXPAND)
        i += 1

        panel1.SetSizer(sizercontrol1)
        sizercontrol1.Fit(panel1)
        add_section_content(self.foldpanels, foldpanel1, panel1)

        # Panel for Additional Data Processing Parameters
        foldpanel1b = self.foldpanels.AddFoldPanel(caption="Additional Data Processing Parameters", collapsed=True,
                                                   cbstyle=style1b)
        panel1b = wx.Panel(foldpanel1b, -1)
        gbox1b = wx.GridBagSizer(wx.VERTICAL)
        i = 0

        self.ctlsmooth = add_numeric_control(self.controls, panel1b, "smooth", size1)
        gbox1b.Add(self.ctlsmooth, (i, 1))
        gbox1b.Add(wx.StaticText(panel1b, label="Gaussian Smoothing: "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1
        if self.imflag == 1:
            gbox1b.Add(wx.StaticText(panel1b, label=" m/z"), (i - 1, 2), flag=wx.ALIGN_CENTER_VERTICAL)
            gbox1b.Add(wx.StaticText(panel1b, label=" A.T."), (i, 2), flag=wx.ALIGN_CENTER_VERTICAL)
            self.ctlsmoothdt = add_numeric_control(self.controls, panel1b, "smoothdt", size1)
            gbox1b.Add(self.ctlsmoothdt, (i, 1))
            i += 1

            self.ctlpusher = add_numeric_control(self.controls, panel1b, "pusher", size1)
            gbox1b.Add(self.ctlpusher, (i, 1))
            gbox1b.Add(wx.StaticText(panel1b, label="Pusher Interval (\u03BCs)"), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
            i += 1

        self.subtypectl = add_dropdown_control(
            self.controls, panel1b, "subtype", choices=self.backgroundchoices
        )
        self.subtypectl.Bind(wx.EVT_MOUSEWHEEL, self.on_mousewheel)
        self.ctlbuff = add_numeric_control(self.controls, panel1b, "subbuff", size1)
        self.subtypectl.SetSelection(2)
        gbox1b.Add(self.subtypectl, (i, 0))
        gbox1b.Add(self.ctlbuff, (i, 1))
        i += 1
        if self.imflag == 1:
            gbox1b.Add(wx.StaticText(panel1b, label=" m/z"), (i - 1, 2), flag=wx.ALIGN_CENTER_VERTICAL)
            self.ctlsubbuffdt = add_numeric_control(self.controls, panel1b, "subbufdt", size1)
            gbox1b.Add(self.ctlsubbuffdt, (i, 1))
            gbox1b.Add(wx.StaticText(panel1b, label=" A.T."), (i, 2), flag=wx.ALIGN_CENTER_VERTICAL)
            i += 1

        self.ctlaccelvolt = add_numeric_control(self.controls, panel1b, "detectoreffva", size1)
        gbox1b.Add(self.ctlaccelvolt, (i, 1), span=(1, 1))
        gbox1b.Add(wx.StaticText(panel1b, label="Acceleration Voltage (kV): "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlintthresh = add_numeric_control(self.controls, panel1b, "intthresh", size1)
        gbox1b.Add(self.ctlintthresh, (i, 1), span=(1, 1))
        gbox1b.Add(wx.StaticText(panel1b, label="Intensity Threshold: "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        if self.config.imflag == 0:
            self.ctldatareductionpercent = add_numeric_control(self.controls, panel1b, "reductionpercent", size1)
            gbox1b.Add(self.ctldatareductionpercent, (i, 1), span=(1, 1))
            gbox1b.Add(wx.StaticText(panel1b, label="Data Reduction (%): "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
            i += 1

            self.ctldatanorm = add_checkbox_control(self.controls, panel1b, "datanorm", "Normalize Data")
            self.ctldatanorm.SetValue(True)
            gbox1b.Add(self.ctldatanorm, (i, 0), span=(1, 2))
            i += 1

        self.ctlsmashflag = wx.CheckBox(panel1b, label="Remove Noise Peaks")
        self.parent.Bind(wx.EVT_CHECKBOX, self.on_check_smash, self.ctlsmashflag)
        gbox1b.Add(self.ctlsmashflag, (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlbinsize = add_numeric_control(self.controls, panel1b, "mzbins", size1)
        gbox1b.Add(self.ctlbinsize, (i, 1))
        gbox1b.Add(wx.StaticText(panel1b, label="Bin Every: "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        if self.config.imflag == 0:
            self.ctlbintype = add_dropdown_control(self.controls, panel1b, "linflag", wx.Size(240, 50))
            self.ctlbintype.Bind(wx.EVT_MOUSEWHEEL, self.on_mousewheel)
            gbox1b.Add(self.ctlbintype, (i, 0), span=(1, 2))
            i += 1
        else:
            self.ctlconvertflag = wx.CheckBox(panel1b, label="Compress when converting to .txt")
            self.ctlconvertflag.SetValue(True)
            gbox1b.Add(self.ctlconvertflag, (i, 0), span=(1, 2))
            i += 1

        # Data processing controls that the UniDecPrep denoiser skips; grayed out while it is checked.
        self.denoise_skipped_controls = [
            getattr(self, name) for name in (
                "ctlbackcheck", "ctlsmooth", "subtypectl", "ctlbuff", "ctlaccelvolt", "ctlintthresh",
                "ctldatareductionpercent", "ctldatanorm", "ctlsmashflag", "ctlbinsize", "ctlbintype")
            if hasattr(self, name)]

        panel1b.SetSizer(gbox1b)
        gbox1b.Fit(panel1b)

        self.foldpanels.AddFoldPanelWindow(foldpanel1b, panel1b, fpb.FPB_ALIGN_WIDTH)

        if self.config.imflag == 1:
            self.foldpanels.AddFoldPanelWindow(foldpanel1b, wx.StaticText(foldpanel1b, -1, " "), fpb.FPB_ALIGN_WIDTH)

        if self.config.imflag == 1:
            foldpanel1c = self.foldpanels.AddFoldPanel(caption="Ion Mobility Parameters", collapsed=False,
                                                       cbstyle=style1c)
            self.calibration_fold = foldpanel1c
            calibration_panel = wx.Panel(foldpanel1c)
            layout = wx.BoxSizer(wx.VERTICAL)
            self.ctltwave = wx.RadioBox(calibration_panel, label="", choices=["Linear Cell", "Travelling Wave"])
            self.parent.Bind(wx.EVT_RADIOBOX, self.pres.on_flip_twave, self.ctltwave)
            layout.Add(self.ctltwave)
            self.calibration_fields = wx.Panel(calibration_panel)
            self.calibration_fields.SetSizer(wx.GridBagSizer(wx.VERTICAL))
            layout.Add(self.calibration_fields)
            layout.Add(wx.StaticText(calibration_panel, label=" "))
            calibration_panel.SetSizer(layout)
            self._build_calibration_fields()
            layout.Fit(calibration_panel)
            self.foldpanels.AddFoldPanelWindow(foldpanel1c, calibration_panel, fpb.FPB_ALIGN_WIDTH)

        # Panel for unidec Parameters
        foldpanel2 = self.foldpanels.AddFoldPanel(caption="UniDec Parameters", collapsed=False, cbstyle=style2)
        panel2 = wx.Panel(foldpanel2, -1)
        sizercontrol2 = wx.GridBagSizer(wx.VERTICAL)

        self.ctlstartz = add_numeric_control(self.controls, panel2, "startz", wx.Size(60, -1))
        self.ctlendz = add_numeric_control(self.controls, panel2, "endz", wx.Size(60, -1))
        zrange = wx.BoxSizer(wx.HORIZONTAL)
        zrange.Add(wx.StaticText(panel2, label="Charge Range: "), 0, wx.ALIGN_CENTER_VERTICAL)
        zrange.Add(self.ctlstartz)
        zrange.Add(wx.StaticText(panel2, label=" to "), 0, wx.ALIGN_CENTER_VERTICAL)
        zrange.Add(self.ctlendz)

        self.ctlmasslb = add_numeric_control(self.controls, panel2, "masslb", wx.Size(60, -1))
        self.ctlmassub = add_numeric_control(self.controls, panel2, "massub", wx.Size(70, -1))
        massrange = wx.BoxSizer(wx.HORIZONTAL)
        massrange.Add(wx.StaticText(panel2, label="Mass Range: "), 0, wx.ALIGN_CENTER_VERTICAL)
        massrange.Add(self.ctlmasslb)
        massrange.Add(wx.StaticText(panel2, label=" to "), 0, wx.ALIGN_CENTER_VERTICAL)
        massrange.Add(self.ctlmassub)
        massrange.Add(wx.StaticText(panel2, label=" Da  "), 0, wx.ALIGN_CENTER_VERTICAL)

        i = 0
        sizercontrol2.Add(zrange, (i, 0), span=(1, 2))
        i += 1
        sizercontrol2.Add(massrange, (i, 0), span=(1, 2))
        i += 1

        if self.config.imflag == 1:
            self.ctlccslb = add_numeric_control(self.controls, panel2, "ccslb", wx.Size(60, -1))
            self.ctlccsub = add_numeric_control(self.controls, panel2, "ccsub", wx.Size(70, -1))
            ccsrange = wx.BoxSizer(wx.HORIZONTAL)
            ccsrange.Add(wx.StaticText(panel2, label="CCS Range: "), 0, wx.ALIGN_CENTER_VERTICAL)
            ccsrange.Add(self.ctlccslb)
            ccsrange.Add(wx.StaticText(panel2, label=" to "), 0, wx.ALIGN_CENTER_VERTICAL)
            ccsrange.Add(self.ctlccsub)
            ccsrange.Add(wx.StaticText(panel2, label=" \u212B\u00B2  "), 0, wx.ALIGN_CENTER_VERTICAL)
            sizercontrol2.Add(ccsrange, (i, 0), span=(1, 2))
            i += 1

            self.ctlccsbins = add_numeric_control(self.controls, panel2, "ccsbins", size1)
            sizercontrol2.Add(self.ctlccsbins, (i, 1), span=(1, 2))
            sizercontrol2.Add(wx.StaticText(panel2, label="Sample CCS Every (\u212B\u00B2): "), (i, 0),
                              flag=wx.ALIGN_CENTER_VERTICAL)
            i += 1

        self.ctlmassbins = add_numeric_control(self.controls, panel2, "massbins", size1)
        sizercontrol2.Add(self.ctlmassbins, (i, 1), span=(1, 2))
        sizercontrol2.Add(wx.StaticText(panel2, label="Sample Mass Every (Da): "), (i, 0),
                          flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.rununidec = wx.Button(panel2, -1, "Run UniDec")
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_unidec_button, self.rununidec)
        sizercontrol2.Add(self.rununidec, (i, 0), span=(1, 2), flag=wx.EXPAND)
        i += 1

        panel2.SetSizer(sizercontrol2)
        sizercontrol2.Fit(panel2)
        add_section_content(self.foldpanels, foldpanel2, panel2)

        # Quick Access Panel
        foldpanel2a = self.foldpanels.AddFoldPanel(caption="Quick Controls", collapsed=False, cbstyle=style2)
        panel2a = wx.Panel(foldpanel2a, -1)
        sizercontrol2a = wx.GridBagSizer(wx.VERTICAL)
        i = 0

        self.ctlzsmoothcheck = wx.CheckBox(panel2a, label="Smooth Charge States Distributions", style=wx.CHK_3STATE)
        self.parent.Bind(wx.EVT_CHECKBOX, self.on_z_smooth, self.ctlzsmoothcheck)
        sizercontrol2a.Add(self.ctlzsmoothcheck, (i, 0), span=(1, 2), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlpeakwidthcheck = wx.CheckBox(panel2a, label="Use Automatic m/z Peak Width", style=wx.CHK_3STATE)
        self.parent.Bind(wx.EVT_CHECKBOX, self.on_pw_check, self.ctlpeakwidthcheck)
        sizercontrol2a.Add(self.ctlpeakwidthcheck, (i, 0), span=(1, 2), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        if self.config.imflag == 0:
            self.ctlpselect = wx.RadioBox(panel2a, label="Smooth Nearby Points",
                                          choices=["None", "Some", "Lots", "Other"])
            self.parent.Bind(wx.EVT_RADIOBOX, self.on_p_select, self.ctlpselect)
            sizercontrol2a.Add(self.ctlpselect, (i, 0), span=(1, 2), flag=wx.ALIGN_CENTER_VERTICAL)
            i += 1

            self.ctlbselect = wx.RadioBox(panel2a, label="Suppress Artifacts",
                                          choices=["None", "Some", "Lots", "Other"])
            self.parent.Bind(wx.EVT_RADIOBOX, self.on_b_select, self.ctlbselect)
            sizercontrol2a.Add(self.ctlbselect, (i, 0), span=(1, 2), flag=wx.ALIGN_CENTER_VERTICAL)
            i += 1

        self.ctlmolig = add_numeric_control(self.controls, panel2a, "molig", size1)
        self.ctlmsmoothcheck = wx.CheckBox(panel2a, label="Mass Differences (Da): ", style=wx.CHK_3STATE)
        self.parent.Bind(wx.EVT_CHECKBOX, self.on_m_smooth, self.ctlmsmoothcheck)
        # sizercontrol2.Add(wx.StaticText(panel2, label="Mass Difference (Da): "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        sizercontrol2a.Add(self.ctlmsmoothcheck, (i, 0), span=(1, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        sizercontrol2a.Add(self.ctlmolig, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        panel2a.SetSizer(sizercontrol2a)
        sizercontrol2a.Fit(panel2a)
        add_section_content(self.foldpanels, foldpanel2a, panel2a)

        # Panel for Additional Restraints
        foldpanel2b = self.foldpanels.AddFoldPanel(caption="Additional Deconvolution Parameters", collapsed=True,
                                                   cbstyle=style2b)
        panel2b = wx.Panel(foldpanel2b, -1)
        gbox2b = wx.GridBagSizer(wx.VERTICAL)

        self.ctlmzsig = add_numeric_control(self.controls, panel2b, "mzsig", size1)
        self.ctlpsfun = add_choice_control(self.controls, panel2b, "psfun", "Peak Shape Function")
        i = 0
        gbox2b.Add(self.ctlmzsig, (i, 1), span=(1, 2))
        gbox2b.Add(wx.StaticText(panel2b, label="Peak FWHM (Th): "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1
        gbox2b.Add(self.ctlpsfun, (i, 0), span=(1, 2))
        i += 1

        if self.config.imflag == 1:
            self.ctldtsig = add_numeric_control(self.controls, panel2b, "dtsig", size1)
            gbox2b.Add(self.ctldtsig, (i, 1), span=(1, 2))
            gbox2b.Add(wx.StaticText(panel2b, label="Peak FWHM (ms): "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
            i += 1

        self.ctlzzsig = add_numeric_control(self.controls, panel2b, "zzsig", size1)
        gbox2b.Add(wx.StaticText(panel2b, label="Charge Smooth Width: "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        gbox2b.Add(self.ctlzzsig, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlpsig = add_numeric_control(self.controls, panel2b, "psig", size1)
        gbox2b.Add(wx.StaticText(panel2b, label="Point Smooth Width: "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        gbox2b.Add(self.ctlpsig, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlmsig = add_numeric_control(self.controls, panel2b, "msig", size1)
        gbox2b.Add(wx.StaticText(panel2b, label="Mass Smooth Width: "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        gbox2b.Add(self.ctlmsig, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        if self.config.imflag == 1:
            self.ctlcsig = add_numeric_control(self.controls, panel2b, "ccssig", size1)
            gbox2b.Add(wx.StaticText(panel2b, label="CCS Smooth Width: "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
            gbox2b.Add(self.ctlcsig, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
            i += 1

        self.ctlbeta = add_numeric_control(self.controls, panel2b, "beta", size1)
        gbox2b.Add(wx.StaticText(panel2b, label="Beta: "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        gbox2b.Add(self.ctlbeta, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlsuppressiontopn = add_numeric_control(self.controls, panel2b, "suppression_topn", size1)
        gbox2b.Add(wx.StaticText(panel2b, label="Suppression Top N Charges: "), (i, 0),
                   flag=wx.ALIGN_CENTER_VERTICAL)
        gbox2b.Add(self.ctlsuppressiontopn, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlsuppressiontopx = add_numeric_control(self.controls, panel2b, "suppression_topx", size1)
        gbox2b.Add(wx.StaticText(panel2b, label="Suppression Top X %: "), (i, 0),
                   flag=wx.ALIGN_CENTER_VERTICAL)
        gbox2b.Add(self.ctlsuppressiontopx, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlsuppressionsatellite = add_numeric_control(self.controls, panel2b, "suppression_satellite", size1)
        gbox2b.Add(wx.StaticText(panel2b, label="Suppression Satellites: "), (i, 0),
                   flag=wx.ALIGN_CENTER_VERTICAL)
        gbox2b.Add(self.ctlsuppressionsatellite, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        gbox2b.Add(wx.StaticText(panel2b, label="Suppression Harmonics: "), (i, 0),
                   flag=wx.ALIGN_CENTER_VERTICAL)
        self.ctlsuppressionharmonic = add_checkbox_control(self.controls, panel2b, "suppression_harmonic", "")
        gbox2b.Add(self.ctlsuppressionharmonic, (i, 1), span=(1, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlsuppressionstartit = add_numeric_control(self.controls, panel2b, "suppression_startit", size1)
        gbox2b.Add(wx.StaticText(panel2b, label="Suppression Start Iteration: "), (i, 0),
                   flag=wx.ALIGN_CENTER_VERTICAL)
        gbox2b.Add(self.ctlsuppressionstartit, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1



        self.ctlnumit = add_numeric_control(self.controls, panel2b, "numit", size1)
        gbox2b.Add(wx.StaticText(panel2b, label='Maximum # of Iterations: '), (i, 0),
                   flag=wx.ALIGN_CENTER_VERTICAL)
        gbox2b.Add(self.ctlnumit, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlpoolflag = add_choice_control(self.controls, panel2b, "poolflag", "m/z to Mass Transformation")
        gbox2b.Add(self.ctlpoolflag, (i, 0), span=(1, 2), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlrawflag = add_choice_control(self.controls, panel2b, "rawflag", "Output Type")
        gbox2b.Add(self.ctlrawflag, (i, 0), span=(1, 2), flag=wx.EXPAND)
        i += 1

        self.ctladductmass = add_numeric_control(self.controls, panel2b, "adductmass", size1)
        gbox2b.Add(self.ctladductmass, (i, 1), span=(1, 1))
        gbox2b.Add(wx.StaticText(panel2b, label="Adduct Mass (Da): "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlnegmode = wx.CheckBox(panel2b, label="Negative Mode")
        gbox2b.Add(self.ctlnegmode, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        self.parent.Bind(wx.EVT_CHECKBOX, self.export_gui_to_config, self.ctlnegmode)

        self.ctlmanualassign = wx.CheckBox(panel2b, label="Manual Mode")
        self.parent.Bind(wx.EVT_CHECKBOX, self.on_check_manual, self.ctlmanualassign)
        gbox2b.Add(self.ctlmanualassign, (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        if self.config.imflag == 0:
            # self.ctlisotopemode = wx.CheckBox(panel2b, label="Isotope Mode")
            # self.ctlisotopemode = wx.Choice(panel2b, -1, size=wx.Size(100, -1), choices=self.config.isotopechoices)
            # self.ctlisotopemode.Bind(wx.EVT_MOUSEWHEEL, self.on_mousewheel)
            # gbox2b.Add(self.ctlisotopemode, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)

            self.ctlorbimode = add_checkbox_control(self.controls, panel2b, "orbimode", "Charge Scaling")
            gbox2b.Add(self.ctlorbimode, (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
            if self.config.net_available():
                self.ctlnetflag = add_checkbox_control(self.controls, panel2b, "netflag", "UniDecNet (Experimental)")
                gbox2b.Add(self.ctlnetflag, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
            i += 1

        mlsizer = wx.BoxSizer(wx.HORIZONTAL)
        self.ctlmasslistflag = wx.CheckBox(panel2b, label="Mass List Window:")
        self.parent.Bind(wx.EVT_CHECKBOX, self.on_mass_list, self.ctlmasslistflag)
        self.ctlmtabsig = add_numeric_control(self.controls, panel2b, "mtabsig", wx.Size(60, -1))
        mlsizer.Add(self.ctlmasslistflag, 0, wx.ALIGN_CENTER_VERTICAL)
        mlsizer.Add(self.ctlmtabsig, 0, wx.ALIGN_CENTER_VERTICAL)
        mlsizer.Add(wx.StaticText(panel2b, label=" Da "), 0, wx.ALIGN_CENTER_VERTICAL)
        gbox2b.Add(mlsizer, (i, 0), span=(1, 2))
        i += 1

        sb = wx.StaticBox(panel2b, label='Native Charge Offset Range')
        sbs = wx.StaticBoxSizer(sb, orient=wx.HORIZONTAL)
        self.ctlminnativez = add_numeric_control(self.controls, sb, "nativezlb", wx.Size(75, -1))
        self.ctlmaxnativez = add_numeric_control(self.controls, sb, "nativezub", wx.Size(75, -1))
        sbs.Add(self.ctlminnativez, flag=wx.LEFT | wx.EXPAND, border=5)
        sbs.Add(wx.StaticText(sb, label=' to '), 0, wx.EXPAND)
        sbs.Add(self.ctlmaxnativez, flag=wx.LEFT | wx.EXPAND, border=5)
        gbox2b.Add(sbs, (i, 0), span=(1, 2), flag=wx.EXPAND)
        i += 1

        if self.config.imflag == 1:
            sb2 = wx.StaticBox(panel2b, label='Native CCS Offset Range')
            sbs2 = wx.StaticBoxSizer(sb2, orient=wx.HORIZONTAL)
            self.ctlnativeccslb = add_numeric_control(self.controls, sb2, "nativeccslb", wx.Size(75, -1))
            self.ctlnativeccsub = add_numeric_control(self.controls, sb2, "nativeccsub", wx.Size(75, -1))
            sbs2.Add(self.ctlnativeccslb, flag=wx.LEFT | wx.EXPAND, border=5)
            sbs2.Add(wx.StaticText(sb2, label=' to '), 0, wx.EXPAND)
            sbs2.Add(self.ctlnativeccsub, flag=wx.LEFT | wx.EXPAND, border=5)
            sbs2.Add(wx.StaticText(sb2, label=" \u212B\u00B2 "), 0, wx.EXPAND)
            gbox2b.Add(sbs2, (i, 0), span=(1, 2), flag=wx.EXPAND)
            i += 1  # Check

        if self.config.imflag != 1:
            ddsizer = wx.BoxSizer(wx.HORIZONTAL)
            self.doubledecflag = wx.CheckBox(panel2b, label="Double Deconvolution")
            self.parent.Bind(wx.EVT_CHECKBOX, self.on_double_dec, self.doubledecflag)
            self.doubledecbutton = wx.Button(panel2b, label="Open kernel file")
            self.parent.Bind(wx.EVT_BUTTON, self.on_open_kernel, self.doubledecbutton)
            ddsizer.Add(self.doubledecflag, 0, wx.ALIGN_CENTER_VERTICAL)
            ddsizer.Add(self.doubledecbutton, 0, wx.ALIGN_CENTER_VERTICAL)
            gbox2b.Add(ddsizer, (i, 0), span=(1, 2))

        panel2b.SetSizer(gbox2b)
        gbox2b.Fit(panel2b)
        add_section_content(self.foldpanels, foldpanel2b, panel2b)

        # Panel for Peak Selection and Plotting
        foldpanel3 = self.foldpanels.AddFoldPanel(caption="Peak Selection and Plotting", collapsed=False,
                                                  cbstyle=style3)
        panel3 = wx.Panel(foldpanel3, -1)

        sizercontrol3 = wx.GridBagSizer(wx.VERTICAL)
        self.ctlwindow = add_numeric_control(self.controls, panel3, "peakwindow", size1)
        self.ctlthresh = add_numeric_control(self.controls, panel3, "peakthresh", size1)

        self.plotbutton = wx.Button(panel3, -1, "Peak Detection")
        self.plotbutton2 = wx.Button(panel3, -1, "Plot Peaks")
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_plot_peaks, self.plotbutton2)
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_pick_peaks, self.plotbutton)

        sizercontrol3.Add(self.ctlwindow, (0, 1))
        sizercontrol3.Add(wx.StaticText(panel3, label="Peak Detection Range (Da): "), (0, 0),
                          flag=wx.ALIGN_CENTER_VERTICAL)
        sizercontrol3.Add(self.ctlthresh, (1, 1))
        sizercontrol3.Add(wx.StaticText(panel3, label="Peak Detection Threshold: "), (1, 0),
                          flag=wx.ALIGN_CENTER_VERTICAL)

        sizercontrol3.Add(self.plotbutton, (2, 0), span=(1, 1), flag=wx.EXPAND)
        sizercontrol3.Add(self.plotbutton2, (2, 1), span=(1, 1), flag=wx.EXPAND)

        panel3.SetSizer(sizercontrol3)
        sizercontrol3.Fit(panel3)
        add_section_content(self.foldpanels, foldpanel3, panel3)

        # Plotting Parameters
        foldpanel3b = self.foldpanels.AddFoldPanel(caption="Additional Plotting Parameters", collapsed=True,
                                                   cbstyle=style3b)
        panel3b = wx.Panel(foldpanel3b, -1)

        gbox3b = wx.GridBagSizer(wx.VERTICAL)

        i = 0

        self.ctl2dcm = wx.ComboBox(panel3b, wx.ID_ANY, style=wx.CB_READONLY)
        self.ctl2dcm.Bind(wx.EVT_MOUSEWHEEL, self.on_mousewheel)

        self.ctlpeakcm = wx.ComboBox(panel3b, wx.ID_ANY, style=wx.CB_READONLY)
        self.ctlpeakcm.Bind(wx.EVT_MOUSEWHEEL, self.on_mousewheel)

        # for mp in self.config.cmaps2:
        #    self.ctl2dcm.Append(mp)
        # for mp in self.config.cmaps:
        #    self.ctlpeakcm.Append(mp)
        self.ctl2dcm.AppendItems(self.config.cmaps2)
        self.ctlpeakcm.AppendItems(self.config.cmaps)
        add_colormap_controls(self.controls, self.ctl2dcm, self.ctlpeakcm)

        gbox3b.Add(self.ctl2dcm, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        gbox3b.Add(wx.StaticText(panel3b, label='2D Color Map: '), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        gbox3b.Add(self.ctlpeakcm, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        gbox3b.Add(wx.StaticText(panel3b, label='Peaks Color Map: '), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctldiscrete = add_checkbox_control(self.controls, panel3b, "discreteplot", "Discrete Plot")
        gbox3b.Add(self.ctldiscrete, (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)

        self.ctlpublicationmode = add_checkbox_control(self.controls, panel3b, "publicationmode", "Publication Mode")
        gbox3b.Add(self.ctlpublicationmode, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlnorm = add_choice_control(self.controls, panel3b, "peaknorm", "Peak Normalization")
        gbox3b.Add(self.ctlnorm, (i, 0), span=(1, 2), flag=wx.EXPAND)
        i += 1

        self.ctlnormpeakthresh = add_checkbox_control(self.controls, panel3b, "normthresh", "Normalize Peak Threshold")
        gbox3b.Add(self.ctlnormpeakthresh, (i, 0), span=(1, 2), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlthresh2 = add_numeric_control(self.controls, panel3b, "peakplotthresh", size1)
        gbox3b.Add(wx.StaticText(panel3b, label="Marker Threshold: "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        gbox3b.Add(self.ctlthresh2, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlsep = add_numeric_control(self.controls, panel3b, "separation", size1)
        gbox3b.Add(wx.StaticText(panel3b, label="Species Separation: "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        gbox3b.Add(self.ctlsep, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        sb2 = wx.StaticBox(panel3b, label='Integration Range')
        sbs2 = wx.StaticBoxSizer(sb2, orient=wx.HORIZONTAL)
        self.ctlintlb = add_numeric_control(self.controls, sb2, "integratelb", (75, -1), display_type=float)
        self.ctlintub = add_numeric_control(self.controls, sb2, "integrateub", (75, -1), display_type=float)
        sbs2.Add(self.ctlintlb, flag=wx.LEFT | wx.EXPAND, border=5)
        sbs2.Add(wx.StaticText(sb2, label=' to '), 0, flag=wx.EXPAND)
        sbs2.Add(self.ctlintub, flag=wx.LEFT | wx.EXPAND, border=5)
        sbs2.Add(wx.StaticText(sb2, label=' Da '), 0, flag=wx.EXPAND)
        gbox3b.Add(sbs2, (i, 0), span=(1, 2), flag=wx.EXPAND)
        i += 1

        self.replotbutton = wx.Button(panel3b, -1, "Replot")
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_replot, self.replotbutton)
        gbox3b.Add(self.replotbutton, (i, 0), span=(1, 1), flag=wx.EXPAND)

        self.compositebutton = wx.Button(panel3b, -1, "Plot Composite")
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_plot_composite, self.compositebutton)
        gbox3b.Add(self.compositebutton, (i, 1), span=(1, 1), flag=wx.EXPAND)
        i += 1

        if self.config.imflag == 1:
            self.cubeplotbutton = wx.Button(panel3b, -1, "Plot Cubes")
            self.parent.Bind(wx.EVT_BUTTON, self.pres.make_cube_plot, self.cubeplotbutton)
            gbox3b.Add(self.cubeplotbutton, (i, 0), span=(1, 2), flag=wx.EXPAND)
            i += 1

        panel3b.SetSizer(gbox3b)
        gbox3b.Fit(panel3b)
        add_section_content(self.foldpanels, foldpanel3b, panel3b)

        # Create plotcontrol panel
        # foldpanel4 = self.foldpanels.AddFoldPanel(caption="Plot Controls", collapsed=False, cbstyle=style3b)
        # pcpanel = PlotControlsPanel(foldpanel4, self.config)
        # self.foldpanels.AddFoldPanelWindow(foldpanel4, pcpanel, fpb.FPB_ALIGN_WIDTH)

        bright = 250
        foldpanel1.SetBackgroundColour(wx.Colour(bright, bright, 255))
        foldpanel1b.SetBackgroundColour(wx.Colour(bright, bright, 255))
        if self.config.imflag == 1:
            foldpanel1c.SetBackgroundColour(wx.Colour(bright, 255, bright))

        foldpanel2.SetBackgroundColour(wx.Colour(255, 255, bright))
        foldpanel2a.SetBackgroundColour(wx.Colour(255, 255, bright))
        foldpanel2b.SetBackgroundColour(wx.Colour(255, 255, bright))

        foldpanel3.SetBackgroundColour(wx.Colour(255, bright, bright))
        foldpanel3b.SetBackgroundColour(wx.Colour(255, bright, bright))

        sizercontrol.SetMinSize(wx.Size(250 + self.config.imflag * 10, 0))

        # Add to sizer and setup
        sizercontrolscrolled = wx.BoxSizer(wx.VERTICAL)
        sizercontrolscrolled.Add(self.foldpanels, 1, wx.EXPAND)
        self.scrolledpanel.SetSizer(sizercontrolscrolled)
        sizercontrolscrolled.Fit(self.scrolledpanel)

        # Add to top control sizer
        sizercontrol.Add(self.scrolledpanel, 1, wx.EXPAND)

        # Bottom Buttons
        if self.config.imflag == 0:
            buttonsizer2 = wx.BoxSizer(wx.HORIZONTAL)
            bsize = wx.Size(45, 25)
            self.mainbutton = wx.Button(self, -1, "Main", size=bsize)
            self.expandbutton = wx.Button(self, -1, "All", size=bsize)
            self.collapsebutton = wx.Button(self, -1, "None", size=bsize)
            self.bluebutton = wx.Button(self, -1, "Blue", size=bsize)
            self.yellowbutton = wx.Button(self, -1, "Yellow", size=bsize)
            self.redbutton = wx.Button(self, -1, "Red", size=bsize)
            self.bluebutton.SetBackgroundColour(wx.Colour(150, 150, 255))
            self.yellowbutton.SetBackgroundColour(wx.Colour(255, 255, 150))
            self.redbutton.SetBackgroundColour(wx.Colour(255, 150, 150))
            self.parent.Bind(wx.EVT_BUTTON, self.on_expand_main, self.mainbutton)
            self.parent.Bind(wx.EVT_BUTTON, self.on_expand_all, self.expandbutton)
            self.parent.Bind(wx.EVT_BUTTON, self.on_collapse_all, self.collapsebutton)
            self.parent.Bind(wx.EVT_BUTTON, self.on_expand_blue, self.bluebutton)
            self.parent.Bind(wx.EVT_BUTTON, self.on_expand_yellow, self.yellowbutton)
            self.parent.Bind(wx.EVT_BUTTON, self.on_expand_red, self.redbutton)
            buttons = [self.mainbutton, self.expandbutton, self.collapsebutton, self.bluebutton, self.yellowbutton,
                       self.redbutton]
            for button in buttons:
                buttonsizer2.Add(button, 0, wx.EXPAND)
            sizercontrol.Add(buttonsizer2, 0, wx.EXPAND)

        # Set top sizer
        self.SetSizer(sizercontrol)
        sizercontrol.Fit(self)

        # Add remaining things
        self.setup_tool_tips()
        self.bind_changes()

    def _build_calibration_fields(self):
        linear_fields = (
            ("ctlvolt", "volt", "Voltage (V): ", None),
            ("ctlpressure", "pressure", "Pressure (Torr): ", None),
            ("ctltemp", "temp", "Temperature (\u00B0C): ", None),
            ("ctlgasmass", "gasmass", "Gas Mass (Da): ", "Mass of gas in drift cell.\nDefault is for Helium."),
            ("ctlto", "tnaught", "Dead Time (t\u2080 in ms): ", None),
            ("ctldriftlength", "driftlength", "Drift Cell Length (m)\nor Beta (Agilent)", None),
        )
        wave_fields = (
            ("ctltcal1", "tcal1", "Calibration Parameter 1: ", None),
            ("ctltcal2", "tcal2", "Calibration Parameter 2: ", None),
            ("ctledc", "edc", "EDC Parameter: ", None),
            ("ctltcal3", "tcal3", "SLIM Param. 3: ", None),
            ("ctltcal4", "tcal4", "SLIM Param. 4: ", None),
            ("ctlgasmass", "gasmass", "Gas Mass (Da): ", "Mass of gas in drift cell.\nDefault is for Nitrogen."),
        )
        panel = self.calibration_fields
        grid = panel.GetSizer()
        grid.Clear(delete_windows=True)
        self.calibration_controls.clear()
        self.twave = self.config.twaveflag > 0
        self.parent.twave = self.twave
        self.ctltwave.SetSelection(int(self.twave))
        fields, inactive = (wave_fields, linear_fields) if self.twave else (linear_fields, wave_fields)
        for name, _, _, _ in inactive:
            self.__dict__.pop(name, None)
        self.__dict__.pop("ctltwavecaltype", None)

        for row, (name, key, label, tooltip) in enumerate(fields):
            control = add_numeric_control(self.calibration_controls, panel, key, wx.Size(75, -1), tooltip=tooltip)
            setattr(self, name, control)
            grid.Add(control, (row, 1))
            grid.Add(wx.StaticText(panel, label=label), (row, 0), flag=wx.ALIGN_CENTER_VERTICAL)

        if self.twave:
            self.ctltwavecaltype = wx.Choice(panel, choices=list(self.config.twavedict.values()))
            self.ctltwavecaltype.Bind(wx.EVT_MOUSEWHEEL, self.on_mousewheel)
            grid.Add(self.ctltwavecaltype, (len(fields), 1))
            grid.Add(wx.StaticText(panel, label="Calibration Type: "), (len(fields), 0),
                     flag=wx.ALIGN_CENTER_VERTICAL)
        panel.InvalidateBestSize()

    def update_calibration_fields(self):
        if self.twave != (self.config.twaveflag > 0):
            self._build_calibration_fields()
            panel = self.calibration_fields.GetParent()
            panel.GetSizer().Fit(panel)
            self.calibration_fold.InvalidateBestSize()
            self.calibration_fold.ResizePanel()
            self.foldpanels.RefreshPanelsFrom(self.calibration_fold)
        for control in self.calibration_controls:
            control.load(self.config)
        if self.twave:
            self.ctltwavecaltype.SetSelection(list(self.config.twavedict).index(self.config.twaveflag))

    def import_config_to_gui(self):
        """
        Imports parameters from the config object to the GUI.
        :return: None
        """

        tstart = time.perf_counter()
        self.Freeze()
        self.update_flag = False
        if self.config.batchflag == 0:

            if self.config.imflag == 0 and self.config.linflag not in range(self.ctlbintype.GetCount()):
                self.config.linflag = 2
            if self.config.imflag == 1:
                self.update_calibration_fields()
            for control in self.controls:
                control.load(self.config)
            self.ctlmasslistflag.SetValue(self.config.mfileflag)
            if self.config.imflag == 0:
                if self.config.kernel != "":
                    kernel_name = os.path.splitext(os.path.basename(self.config.kernel))[0]
                    self.doubledecbutton.SetLabel(kernel_name)
                self.doubledecflag.SetValue(self.config.doubledec)  # DoubleDec config import
                self.ctlmanualassign.SetValue(self.config.manualfileflag)
                # self.ctlisotopemode.SetSelection(self.config.isotopemode)


            self.ctlsmashflag.SetValue(self.config.smashflag)

            # self.ctlremoveisotopes.SetSelection(self.config.isomode)

            self.ctlnegmode.SetValue(bool(self.config.adductmass < 0))


            if self.config.imflag == 0:
                try:
                    if self.config.aggressiveflag == 1:
                        self.parent.menu.advancedmenu.Check(id=402, check=True)
                    elif self.config.aggressiveflag == 2:
                        self.parent.menu.advancedmenu.Check(id=403, check=True)
                    else:
                        self.parent.menu.advancedmenu.Check(id=401, check=True)
                except:
                    print("No Menu Found")

            try:
                test = float(self.config.msig)
            except:
                self.config.msig = 0

            if self.config.msig > 0:
                self.parent.SetStatusText(
                    "Oligomer Blur Mass: " + str(self.config.molig) + " Std Dev: " + str(self.config.msig),
                    number=4)
            else:
                self.parent.SetStatusText(" ", number=4)

        # If the batchflag is not 1, it will import the data range as well
        if self.config.batchflag != 1:
            self.ctlminmz.load(self.config)
            self.ctlmaxmz.load(self.config)
            if self.config.imflag == 1:
                self.ctlmindt.load(self.config)
                self.ctlmaxdt.load(self.config)
        # print("4: %.2gs" % (time.perf_counter() - tstart))
        self.update_flag = True
        try:
            self.update_quick_controls()
        except Exception as e:
            print("Error updating quick controls", e)
        # print("5: %.2gs" % (time.perf_counter() - tstart))
        self.update_denoise_controls()
        self.Thaw()

    def export_gui_to_config(self, e=None):
        """
        Exports parameters from the GUI to the config object.
        :return: None
        """
        controls = (*self.controls, *self.calibration_controls, self.ctlminmz, self.ctlmaxmz)
        defaults = {}
        if self.config.imflag == 1:
            controls += (self.ctlmindt, self.ctlmaxdt)
            defaults["mzbins"] = IM_MZ_BINS
            if self.twave:
                defaults["gasmass"] = IM_TWAVE_GAS_MASS
        save_parameter_controls((self.config, controls), defaults=defaults)
        self.config.mfileflag = int(self.ctlmasslistflag.GetValue())
        if self.config.imflag == 0:
            self.config.doubledec = self.doubledecflag.GetValue()  # DoubleDec config export
            # self.config.isotopemode = int(self.ctlisotopemode.GetSelection())
            self.config.manualfileflag = int(self.ctlmanualassign.GetValue())
            if self.config.mzbins == 0:
                self.config.linflag = 2
                self.ctlbintype.SetSelection(int(self.config.linflag))
        self.config.smashflag = int(self.ctlsmashflag.GetValue())
        # self.config.isomode = int(self.ctlremoveisotopes.GetSelection())

        apply_adduct_polarity(self.config, self.ctladductmass, self.ctlnegmode.GetValue())


        if self.config.imflag == 1:
            self.config.compressflag = int(self.ctlconvertflag.GetValue())
            if self.twave:
                self.config.twaveflag = list(self.config.twavedict.keys())[self.ctltwavecaltype.GetSelection()]

            if self.config.mindt is None and not ud.isempty(self.pres.eng.data.rawdata3):
                self.config.mindt = np.amin(self.pres.eng.data.rawdata3[:, 1])
            if self.config.maxdt is None and not ud.isempty(self.pres.eng.data.rawdata3):
                self.config.maxdt = np.amax(self.pres.eng.data.rawdata3[:, 1])

        if self.config.minmz is None and not ud.isempty(self.pres.eng.data.rawdata):
            self.config.minmz = float(np.amin(self.pres.eng.data.rawdata[:, 0]))
        if self.config.maxmz is None and not ud.isempty(self.pres.eng.data.rawdata):
            self.config.maxmz = float(np.amax(self.pres.eng.data.rawdata[:, 0]))

        try:
            if self.config.msig > 0:
                self.parent.SetStatusText(
                    "Oligomer Blur Mass: " + str(self.config.molig) + " Std Dev: " + str(self.config.msig),
                    number=4)
            else:
                self.parent.SetStatusText(" ", number=4)
        except:
            self.parent.SetStatusText(" ", number=4)
        # noinspection PyPep8

    def setup_tool_tips(self):
        """
        Sets Tool Tips for items on the Main Panel
        :return: None
        """
        self.plotbutton.SetToolTip(wx.ToolTip("Pick peaks and plot. (Ctrl+P)"))
        self.plotbutton2.SetToolTip(wx.ToolTip("Plot individual peak species in m/z. (Ctrl+K)"))
        self.ctlmasslistflag.SetToolTip(wx.ToolTip(
            "Limit deconvolution to specific masses +/- some window.\nDefine in Tools>Oligomer and Mass Tools."))
        self.rununidec.SetToolTip(wx.ToolTip("Write Configuration File, Run UniDec, and Plot Results. (Ctrl+R)"))
        self.dataprepbutton.SetToolTip(
            wx.ToolTip("Subtract, linearize, smooth, threshold, and write data to file. (Ctrl+D)"))
        self.ctlbackcheck.SetToolTip(wx.ToolTip(
            "Subtract a curved background with a width of 100.\nA filled box means custom background settings are in use."))
        self.ctlmanualassign.SetToolTip(wx.ToolTip("Use manual assignments. See Tools>Manual Assignment"))
        self.ctlsmashflag.SetToolTip(wx.ToolTip("Remove Noise Peaks. See Tools>Select Noise Peaks"))
        self.ctlnegmode.SetToolTip(
            "Use negative ion mode. This makes the adduct mass negative.")
        if self.config.imflag == 0:
            # self.ctlisotopemode.SetToolTip(wx.ToolTip(
            #     "Use isotopic distributions in deconvolution.\nOutput either monoisotopic or average masses"))
            self.doubledecflag.SetToolTip(wx.ToolTip(
                "Deconvolve the mass distribution with the kernel file after the charge deconvolution."))
            self.ctlpselect.SetToolTip(wx.ToolTip(
                "Select whether to smooth nearby data points to have similar charge assignments"))
            self.ctlbselect.SetToolTip(wx.ToolTip(
                "Select whether to suppress deconvolution artifacts"))
        self.replotbutton.SetToolTip(wx.ToolTip("Replot some of the plots. (Ctrl+N)"))
        self.compositebutton.SetToolTip(
            wx.ToolTip("Plot composite of simulated spectra from selected peaks. (Ctrl+C)"))
        self.openbutton.SetToolTip(wx.ToolTip("Open .txt or .mzML file (Ctrl+O)"))
        self.procbutton.SetToolTip(wx.ToolTip("Process Data (Ctrl+D)"))
        self.udbutton.SetToolTip(wx.ToolTip("Run UniDec (Ctrl+R)"))
        self.ppbutton.SetToolTip(wx.ToolTip("Pick Peaks (Ctrl+P)"))
        self.autobutton.SetToolTip(wx.ToolTip("Process Data, Run UniDec, Pick Peaks (Ctrl+E)"))
        if self.config.imflag == 1:
            self.ctlconvertflag.SetToolTip(wx.ToolTip(
                "Bin the m/z axis at the Bin Every value when converting a raw file.\nUncheck to convert at full resolution."))
            self.cubeplotbutton.SetToolTip(wx.ToolTip("Plot the cubes!"))
            self.ctltwave.SetToolTip(wx.ToolTip("Change between Linear Cell and Travelling Wave"))
        self.ctlmsmoothcheck.SetToolTip(
            wx.ToolTip("Select whether to assume a smooth distribution spaced by a known mass difference"))
        self.ctlzsmoothcheck.SetToolTip(
            wx.ToolTip("Select whether to assume a smooth charge state distribution"))
        self.ctlpeakwidthcheck.SetToolTip(
            wx.ToolTip("Select whether to incorporated the automatic peak width in deconvolution"))
        pass

    # .......................................................
    #
    #  The Main Panel
    #
    # .......................................................

    def on_check_manual(self, e):
        """
        Checks the configuration to see if values for manual mode are set. If they are not,
        it opens the window to set the manual assignments.
        :param e: Dummy wx event passed on.
        :return: None
        """
        self.config.manualfileflag = self.ctlmanualassign.GetValue()
        if len(self.config.manuallist) < 1:
            self.pres.on_manual(e)
            if len(self.config.manuallist) < 1:
                self.ctlmanualassign.SetValue(False)

    def on_check_smash(self, e):
        """
        Checks the configuration to see if values for noise smashing are set. If they are not,
        it opens the window to set the smash assignments.
        :param e: Dummy wx event passed on.
        :return: None
        """
        self.config.smashflag = self.ctlsmashflag.GetValue()
        if len(self.config.smashlist) < 1:
            self.pres.on_smash_window(e)
            if len(self.config.smashlist) < 1:
                self.ctlsmashflag.SetValue(False)

    def update_denoise_controls(self, e=None):
        """Grays out the data processing controls that the UniDecPrep denoiser skips while it is checked."""
        denoising = hasattr(self, "ctldenoiseflag") and self.ctldenoiseflag.GetValue()
        for control in self.denoise_skipped_controls:
            control.Enable(not denoising)

    def on_mass_list(self, e):
        """
        Checks the configuration to see if values for the mass list are set. If they are not,
        it opens the window to set the mass list.
        :param e: Dummy wx event passed on.
        :return: None
        """
        self.config.mfileflag = self.ctlmasslistflag.GetValue()
        if len(self.config.masslist) < 1:
            self.pres.on_mass_tools(e)
            if len(self.config.masslist) < 1:
                self.ctlmasslistflag.SetValue(False)

    def on_double_dec(self, e):
        """
        Sets the DoubleDec flag in the config to the appropriate value
        :param e: Dummy wx event. Unused.
        :return: None
        """
        self.config.doubledec = self.doubledecflag.GetValue()
        print("DoubleDec mode is", self.config.doubledec)

    def on_open_kernel(self, e):
        """
        Opens a kernel file and saves the path in the config. The button text is
        also updated to match. Note that the user is supposed to select the raw
        m/z file--the corresponding mass file will be found if it exists. This way,
        possible file naming issues are avoided.
        :param e: Triggering event. Unused.
        :return: None
        """
        kernel_path = self.pres.on_open_kernel()  # The file the user chose
        kernel_path2 = kernel_path  # The _mass.txt file
        if kernel_path is None:
            self.config.kernel = ""
            self.doubledecbutton.SetLabel("")
            print("Kernel File is None")

        else:
            kernel_name = os.path.basename(kernel_path)

            if kernel_name.split('_')[-1] != "mass.txt":
                # If the filename doesn't end in "_mass.txt", it's not a mass file
                is_mass = False
            else:
                # Otherwise, it might be a mass file. Check if linear
                kernel_dat = np.loadtxt(kernel_path)
                kernel_diff = np.diff(kernel_dat[:, 0])
                is_mass = np.all(kernel_diff == kernel_diff[0])
            if not is_mass:  # If not a mass file, find the mass file
                kernel_path2 = ud.get_unidec_output_path(kernel_path, "mass.txt")

            try:
                with open(kernel_path2, "r") as f:
                    self.doubledecbutton.SetLabel(os.path.splitext(os.path.basename(kernel_path2))[0])
                    self.config.kernel = kernel_path2
            except (IOError, FileNotFoundError) as err:
                print("Please deconvolve the m/z file [" + kernel_name + "] with UniDec first.")
            print(self.config.kernel)

    def on_z_smooth(self, e):
        value = self.ctlzsmoothcheck.Get3StateValue()
        if value == 1:
            self.ctlzzsig.SetValue("1")
        elif value == 0:
            self.ctlzzsig.SetValue("0")
        self.export_gui_to_config()

    def on_backcheck(self, e):
        value = self.ctlbackcheck.Get3StateValue()
        if value == 1:
            self.ctlbuff.SetValue("100")
            self.subtypectl.SetSelection(2)
        elif value == 0:
            self.ctlbuff.SetValue("0")
        self.export_gui_to_config()
        self.update_quick_controls()

    def on_m_smooth(self, e):
        value = self.ctlmsmoothcheck.Get3StateValue()
        if value == 1:
            self.ctlmsig.SetValue("1")
        elif value == 0:
            self.ctlmsig.SetValue("0")
        self.export_gui_to_config()

    def on_pw_check(self, e):
        value = self.ctlpeakwidthcheck.Get3StateValue()
        if value == 1:
            self.ctlmzsig.SetValue(str(self.config.automzsig))
            self.ctlpsfun.SetSelection(self.config.autopsfun)
        elif value == 0:
            self.ctlmzsig.SetValue("0")
        self.export_gui_to_config()

    def on_p_select(self, e):
        value = self.ctlpselect.GetSelection()
        self.ctlpsig.SetValue(str(self.psigsettings[value]))
        self.export_gui_to_config()

    def on_b_select(self, e):
        value = self.ctlbselect.GetSelection()
        self.ctlbeta.SetValue(str(self.betasettings[value]))
        self.export_gui_to_config()

    def on_collapse_all(self, e=None):
        num = self.foldpanels.GetCount()
        for i in range(0, num):
            fp = self.foldpanels.GetFoldPanel(i)
            self.foldpanels.Collapse(fp)
        pass

    def on_expand_all(self, e=None):
        num = self.foldpanels.GetCount()
        for i in range(0, num):
            fp = self.foldpanels.GetFoldPanel(i)
            self.foldpanels.Expand(fp)
        pass

    def on_expand_blue(self, e=None):
        num = self.foldpanels.GetCount()
        for i in range(0, num):
            fp = self.foldpanels.GetFoldPanel(i)
            if i in [0, 1]:
                self.foldpanels.Expand(fp)
            else:
                self.foldpanels.Collapse(fp)
        pass

    def on_expand_yellow(self, e=None):
        num = self.foldpanels.GetCount()
        for i in range(0, num):
            fp = self.foldpanels.GetFoldPanel(i)
            if i in [2, 3, 4]:
                self.foldpanels.Expand(fp)
            else:
                self.foldpanels.Collapse(fp)
        pass

    def on_expand_red(self, e=None):
        num = self.foldpanels.GetCount()
        for i in range(0, num):
            fp = self.foldpanels.GetFoldPanel(i)
            if i in [5, 6]:
                self.foldpanels.Expand(fp)
            else:
                self.foldpanels.Collapse(fp)
        pass

    def on_expand_main(self, e=None):
        num = self.foldpanels.GetCount()
        for i in range(0, num):
            fp = self.foldpanels.GetFoldPanel(i)
            if i in [0, 2, 3, 5]:
                self.foldpanels.Expand(fp)
            else:
                self.foldpanels.Collapse(fp)
        pass

    def bind_changes(self, e=None):
        self.parent.Bind(wx.EVT_TEXT, self.update_quick_controls, self.ctlzzsig)
        self.parent.Bind(wx.EVT_TEXT, self.update_quick_controls, self.ctlmsig)
        self.parent.Bind(wx.EVT_TEXT, self.update_quick_controls, self.ctlmzsig)
        self.parent.Bind(wx.EVT_TEXT, self.update_quick_controls, self.ctlbuff)
        self.parent.Bind(wx.EVT_CHOICE, self.update_quick_controls, self.subtypectl)
        self.parent.Bind(wx.EVT_RADIOBOX, self.update_quick_controls, self.ctlpsfun)
        if self.config.imflag == 0:
            self.parent.Bind(wx.EVT_TEXT, self.update_quick_controls, self.ctlbeta)
            self.parent.Bind(wx.EVT_TEXT, self.update_quick_controls, self.ctlpsig)

    def on_mousewheel(self, e):
        pass

    def update_quick_controls(self, e=None):
        if self.update_flag:
            # Background Subtraction
            try:
                value = float(self.ctlbuff.GetValue())
            except:
                value = -1
            selection = self.subtypectl.GetSelection()
            if value == 100 and selection == 2:
                self.ctlbackcheck.Set3StateValue(1)
            elif value == 0:
                self.ctlbackcheck.Set3StateValue(0)
            else:
                self.ctlbackcheck.Set3StateValue(2)

            # Z Box
            try:
                value = float(self.ctlzzsig.GetValue())
            except:
                value = -1
            if value == 0:
                self.ctlzsmoothcheck.Set3StateValue(0)
            elif value == 1:
                self.ctlzsmoothcheck.Set3StateValue(1)
            else:
                self.ctlzsmoothcheck.Set3StateValue(2)

            # M box
            try:
                value = float(self.ctlmsig.GetValue())
            except:
                value = -1
            if value == 0:
                self.ctlmsmoothcheck.Set3StateValue(0)
            elif value == 1:
                self.ctlmsmoothcheck.Set3StateValue(1)
            else:
                self.ctlmsmoothcheck.Set3StateValue(2)

            # PW box
            try:
                value = float(self.ctlmzsig.GetValue())
            except:
                value = -1
            psval = self.ctlpsfun.GetSelection()
            # try:
            #    fwhm, psfun, mid = ud.auto_peak_width(self.pres.eng.data.data2)
            # except:
            #    fwhm = -1
            #    psfun = -1
            if value == 0:
                self.ctlpeakwidthcheck.Set3StateValue(0)
            elif value == self.config.automzsig and psval == self.config.autopsfun:
                self.ctlpeakwidthcheck.Set3StateValue(1)
            else:
                self.ctlpeakwidthcheck.Set3StateValue(2)
                pass

            if self.config.imflag == 0:
                # beta box
                try:
                    value = float(self.ctlbeta.GetValue())
                except:
                    value = -1
                if value == self.betasettings[0]:
                    self.ctlbselect.SetSelection(0)
                elif value == self.betasettings[1]:
                    self.ctlbselect.SetSelection(1)
                elif value == self.betasettings[2]:
                    self.ctlbselect.SetSelection(2)
                else:
                    self.ctlbselect.SetSelection(3)
                    self.betasettings[3] = value
                    pass

                # point box
                try:
                    value = float(self.ctlpsig.GetValue())
                except:
                    value = -1
                if value == self.psigsettings[0]:
                    self.ctlpselect.SetSelection(0)
                elif value == self.psigsettings[1]:
                    self.ctlpselect.SetSelection(1)
                elif value == self.psigsettings[2]:
                    self.ctlpselect.SetSelection(2)
                else:
                    self.ctlpselect.SetSelection(3)
                    self.psigsettings[3] = value
                    pass
