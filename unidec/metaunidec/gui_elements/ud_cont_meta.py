"""Settings panel for the MetaUniDec and UniChrom windows."""

from operator import index
from pathlib import Path

import wx
import wx.lib.agw.foldpanelbar as fpb
from unidec.modules.gui_elements.fold_panels import add_section_content, caption_style
import unidec.tools as ud
import numpy as np
import wx.lib.scrolledpanel as scrolled
from unidec.modules.gui_elements.parameter_controls import (
    NumericParameterCtrl, add_checkbox_control, add_choice_control, add_colormap_controls, add_numeric_control,
    add_dropdown_control, apply_adduct_polarity, save_parameter_controls,
)
from unidec.modules.unidecstructure import UniDecConfig
from unidec.modules.unidec_parameters import META_PLOT_CROSSOVER, META_PLOT_TOTAL
from unidec.modules.isolated_packages import FileDialogs


# noinspection PyMissingConstructor
class main_controls(wx.Panel):
    def __init__(self, parent, config, pres, panel, iconfile, chrom_mode=False):
        super(wx.Panel, self).__init__(panel)
        self.parent = parent
        self.config = config
        self.pres = pres
        self.chrom_mode = chrom_mode
        self.parameter_defaults = None
        if chrom_mode:
            defaults = UniDecConfig()
            defaults.default_high_res()
            self.parameter_defaults = vars(defaults)
        self.backgroundchoices = self.config.backgroundchoices
        self.psigsettings = [0, 1, 10, 100]
        self.betasettings = [0, 50, 500, 1000]
        self.update_flag = True
        self.controls = []

        # Get a few tool bar icons
        tsize = (16, 16)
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
        bsize = (50, 25)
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
        size1 = (75, -1)
        self.scrolledpanel = scrolled.ScrolledPanel(self, style=wx.ALL | wx.EXPAND)
        self.scrolledpanel.SetupScrolling()
        self.foldpanels = fpb.FoldPanelBar(self.scrolledpanel, -1, size=(250, 1900), agwStyle=fpb.FPB_VERTICAL)
        bright = 150
        bright2 = 200
        style1 = caption_style((bright, bright, 255))
        style2 = caption_style((255, 255, bright))
        style2b = caption_style((255, 255, bright2))
        style3 = caption_style((255, bright, bright))
        style3b = caption_style((255, bright2, bright2))

        # Panel to set the data prep controls
        foldpanel1 = self.foldpanels.AddFoldPanel(caption="Data Processing", collapsed=False, cbstyle=style1)
        panel1 = wx.Panel(foldpanel1, -1)
        sizercontrol1 = wx.GridBagSizer(wx.VERTICAL)

        self.ctlminmz = NumericParameterCtrl(panel1, "minmz", (50, -1))
        self.ctlmaxmz = NumericParameterCtrl(panel1, "maxmz", (60, -1))
        mzrange = wx.BoxSizer(wx.HORIZONTAL)
        mzrange.Add(wx.StaticText(panel1, label="m/z: "), 0, wx.ALIGN_CENTER_VERTICAL)
        mzrange.Add(self.ctlminmz)
        mzrange.Add(wx.StaticText(panel1, label=" to "), 0, wx.ALIGN_CENTER_VERTICAL)
        mzrange.Add(self.ctlmaxmz)
        mzrange.Add(wx.StaticText(panel1, label=" Th "), 0, wx.ALIGN_CENTER_VERTICAL)
        self.fullbutton = wx.Button(panel1, -1, "Full", size=(40, 25))
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_full, self.fullbutton)
        mzrange.Add(self.fullbutton)

        i=0
        sizercontrol1.Add(mzrange, (i, 0), span=(1, 5))
        i+=1

        # self.subtypectl = wx.Choice(panel1, -1, choices=self.backgroundchoices)

        self.ctlbuff = add_numeric_control(self.controls, panel1, "subbuff", size1)
        # self.ctlsmooth = wx.TextCtrl(panel1, value="", size=size1)
        self.ctlbinsize = add_numeric_control(self.controls, panel1, "mzbins", size1)
        self.ctldatareductionpercent = add_numeric_control(self.controls, panel1, "reductionpercent", size1)

        # sizercontrol1.Add(self.subtypectl, (1 + self.config.imflag, 0))
        sizercontrol1.Add(wx.StaticText(panel1, label="Background Subtraction: "), (i, 0),
                          flag=wx.ALIGN_CENTER_VERTICAL)
        sizercontrol1.Add(self.ctlbuff, (i, 1))
        i += 1
        # sizercontrol1.Add(self.ctlsmooth, (2 + self.config.imflag * 2, 1))
        # sizercontrol1.Add(wx.StaticText(panel1, label="Gaussian Smoothing: "), (2 + self.config.imflag * 2, 0),
        #                  flag=wx.ALIGN_CENTER_VERTICAL)
        sizercontrol1.Add(self.ctlbinsize, (i, 1))
        sizercontrol1.Add(wx.StaticText(panel1, label="Bin Every: "), (i, 0),
                          flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        sizercontrol1.Add(self.ctldatareductionpercent, (i, 1), span=(1, 1))
        sizercontrol1.Add(wx.StaticText(panel1, label="Data Reduction (%): "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlintthresh = add_numeric_control(self.controls, panel1, "intthresh", size1)
        sizercontrol1.Add(self.ctlintthresh, (i, 1), span=(1, 1))
        sizercontrol1.Add(wx.StaticText(panel1, label="Intensity Threshold: "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctldatanorm = add_checkbox_control(self.controls, panel1, "datanorm", "Normalize Data")
        sizercontrol1.Add(self.ctldatanorm, (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.dataprepbutton = wx.Button(panel1, -1, "Process Data")
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_dataprep_button, self.dataprepbutton)
        sizercontrol1.Add(self.dataprepbutton, (i, 0), span=(1, 2), flag=wx.EXPAND)

        panel1.SetSizer(sizercontrol1)
        sizercontrol1.Fit(panel1)
        add_section_content(self.foldpanels, foldpanel1, panel1)

        # Panel for UniDec Parameters
        foldpanel2 = self.foldpanels.AddFoldPanel(caption="UniDec Parameters", collapsed=False, cbstyle=style2)
        panel2 = wx.Panel(foldpanel2, -1)
        sizercontrol2 = wx.GridBagSizer(wx.VERTICAL)

        self.ctlstartz = add_numeric_control(self.controls, panel2, "startz", (60, -1))
        self.ctlendz = add_numeric_control(self.controls, panel2, "endz", (60, -1))
        zrange = wx.BoxSizer(wx.HORIZONTAL)
        zrange.Add(wx.StaticText(panel2, label="Charge Range: "), 0, wx.ALIGN_CENTER_VERTICAL)
        zrange.Add(self.ctlstartz)
        zrange.Add(wx.StaticText(panel2, label=" to "), 0, wx.ALIGN_CENTER_VERTICAL)
        zrange.Add(self.ctlendz)

        self.ctlmasslb = add_numeric_control(self.controls, panel2, "masslb", (60, -1))
        self.ctlmassub = add_numeric_control(self.controls, panel2, "massub", (70, -1))
        massrange = wx.BoxSizer(wx.HORIZONTAL)
        massrange.Add(wx.StaticText(panel2, label="Mass Range: "), 0, wx.ALIGN_CENTER_VERTICAL)
        massrange.Add(self.ctlmasslb)
        massrange.Add(wx.StaticText(panel2, label=" to "), 0, wx.ALIGN_CENTER_VERTICAL)
        massrange.Add(self.ctlmassub)
        massrange.Add(wx.StaticText(panel2, label=" Da  "), 0, wx.ALIGN_CENTER_VERTICAL)

        self.ctlmassbins = add_numeric_control(self.controls, panel2, "massbins", size1)

        self.rununidec = wx.Button(panel2, -1, "Run UniDec")
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_unidec_button, self.rununidec)

        sizercontrol2.Add(zrange, (0, 0), span=(1, 2))
        sizercontrol2.Add(massrange, (1, 0), span=(1, 2))
        sizercontrol2.Add(self.ctlmassbins, (2, 1), span=(1, 2))
        sizercontrol2.Add(wx.StaticText(panel2, label="Sample Mass Every (Da): "), (2, 0),
                          flag=wx.ALIGN_CENTER_VERTICAL)

        sizercontrol2.Add(self.rununidec, (3, 0), span=(1, 2), flag=wx.EXPAND)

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

        if self.chrom_mode:
            self.ctldtsig = add_numeric_control(
                self.controls, panel2a, "chromsig", size1,
                display_type=lambda value: value or 0
            )
            sizercontrol2a.Add(wx.StaticText(panel2a, label="Chrom. Peak Width: "), (i, 0),
                               flag=wx.ALIGN_CENTER_VERTICAL)
            sizercontrol2a.Add(self.ctldtsig, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
            i += 1
            self.ctlUCtype = wx.Choice(panel2a, choices=["Scans", "Time"])
            self.parent.Bind(wx.EVT_CHOICE, self.on_uctype, self.ctlUCtype)
            sizercontrol2a.Add(wx.StaticText(panel2a, label="Peak Width Units: "), (i, 0),
                               flag=wx.ALIGN_CENTER_VERTICAL)
            sizercontrol2a.Add(self.ctlUCtype, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
            i += 1
            self.ctlUClineardecon = add_checkbox_control(
                self.controls, panel2a, "UClineardecon", "Linearize Before Coupled Deconvolution"
            )
            sizercontrol2a.Add(self.ctlUClineardecon, (i, 0), span=(1, 2),
                               flag=wx.ALIGN_CENTER_VERTICAL)
            i += 1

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

        i = 0
        self.ctlmzsig = add_numeric_control(self.controls, panel2b, "mzsig", size1)
        gbox2b.Add(self.ctlmzsig, (i, 1), span=(1, 2))
        gbox2b.Add(wx.StaticText(panel2b, label="Peak FWHM (Th): "), (i, 0),
                   flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlpsfun = add_choice_control(self.controls, panel2b, "psfun", "Peak Shape Function")
        gbox2b.Add(self.ctlpsfun, (i, 0), span=(1, 2))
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
        gbox2b.Add(self.ctlsuppressionharmonic, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlsuppressionstartit = add_numeric_control(self.controls, panel2b, "suppression_startit", size1)
        gbox2b.Add(wx.StaticText(panel2b, label="Suppression Start Iteration: "), (i, 0),
                   flag=wx.ALIGN_CENTER_VERTICAL)
        gbox2b.Add(self.ctlsuppressionstartit, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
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

        # self.ctlmolig = wx.TextCtrl(panel2b, value="", size=size1)
        # gbox2b.Add(wx.StaticText(panel2b, label="Mass Difference (Da): "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        # gbox2b.Add(self.ctlmolig, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        # i += 1

        sb = wx.StaticBox(panel2b, label='Native Charge Offset Range')
        sbs = wx.StaticBoxSizer(sb, orient=wx.HORIZONTAL)
        self.ctlminnativez = add_numeric_control(self.controls, sb, "nativezlb", (75, -1))
        self.ctlmaxnativez = add_numeric_control(self.controls, sb, "nativezub", (75, -1))
        sbs.Add(self.ctlminnativez, flag=wx.LEFT | wx.EXPAND, border=5)
        sbs.Add(wx.StaticText(sb, label=' to '), 0, wx.EXPAND)
        sbs.Add(self.ctlmaxnativez, flag=wx.LEFT | wx.EXPAND, border=5)
        gbox2b.Add(sbs, (i, 0), span=(1, 2), flag=wx.EXPAND)
        i += 1

        self.ctlisotopemode = add_dropdown_control(
            self.controls, panel2b, "isotopemode", (100, -1), choices=self.config.isotopechoices, selection_type=index
        )
        self.ctlisotopemode.Bind(wx.EVT_MOUSEWHEEL, self.on_mousewheel)
        gbox2b.Add(self.ctlisotopemode, (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)

        self.ctlmanualassign = wx.CheckBox(panel2b, label="Manual Mode")
        self.parent.Bind(wx.EVT_CHECKBOX, self.on_check_manual, self.ctlmanualassign)
        gbox2b.Add(self.ctlmanualassign, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlorbimode = add_checkbox_control(self.controls, panel2b, "orbimode", "Charge Scaling", load_type=index)
        gbox2b.Add(self.ctlorbimode, (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)

        self.ctlnegmode = wx.CheckBox(panel2b, label="Negative Mode")
        gbox2b.Add(self.ctlnegmode, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        self.parent.Bind(wx.EVT_CHECKBOX, self.export_gui_to_config, self.ctlnegmode)
        self.ctlnegmode.SetToolTip(
            "Use negative ion mode. This makes the adduct mass negative.")
        i += 1

        mlsizer = wx.BoxSizer(wx.HORIZONTAL)
        self.ctlmasslistflag = wx.CheckBox(panel2b, label="Mass List Window:")
        self.parent.Bind(wx.EVT_CHECKBOX, self.on_mass_list, self.ctlmasslistflag)
        self.ctlmtabsig = add_numeric_control(self.controls, panel2b, "mtabsig", (60, -1))
        mlsizer.Add(self.ctlmasslistflag, 0, wx.ALIGN_CENTER_VERTICAL)
        mlsizer.Add(self.ctlmtabsig, 0, wx.ALIGN_CENTER_VERTICAL)
        mlsizer.Add(wx.StaticText(panel2b, label=" Da "), 0, wx.ALIGN_CENTER_VERTICAL)
        gbox2b.Add(mlsizer, (i, 0), span=(1, 2))
        i += 1

        self.ctlpoolflag = add_choice_control(self.controls, panel2b, "poolflag", "m/z to Mass Transformation")
        gbox2b.Add(self.ctlpoolflag, (i, 0), span=(1, 2), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlrawflag = add_choice_control(
            self.controls, panel2b, "rawflag", "Output Representation", majorDimension=2
        )
        gbox2b.Add(self.ctlrawflag, (i, 0), span=(1, 2), flag=wx.EXPAND)
        i += 1

        if self.chrom_mode:
            self.ctlrescale_newblur = add_checkbox_control(
                self.controls, panel2b, "rescale_newblur", "Rescale Reconvolved Output"
            )
            self.ctlrescale_newblur.SetToolTip(
                "In coupled mode, scale all reconvolved windows by the same factor. "
                "Normalize Data takes precedence."
            )
            gbox2b.Add(self.ctlrescale_newblur, (i, 0), span=(1, 2), flag=wx.ALIGN_CENTER_VERTICAL)
            i += 1
            self.ctldoubledec = add_checkbox_control(
                self.controls, panel2b, "doubledec", "Double Deconvolution", save_type=bool
            )
            self.ctldoubledec.SetToolTip(
                "Sharpen the mass spectrum in each coupled window while preserving its integrated intensity."
            )
            self.doubledec_kernel_button = wx.Button(panel2b, label="Open Kernel...")
            self.doubledec_kernel_button.Bind(wx.EVT_BUTTON, self.on_open_doubledec_kernel)
            gbox2b.Add(self.ctldoubledec, (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
            gbox2b.Add(self.doubledec_kernel_button, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
            i += 1

        self.ctlmetafast = add_choice_control(
            self.controls, panel2b, "meta_fast", "Per-Spectrum Output", selection_type=index
        )
        gbox2b.Add(self.ctlmetafast, (i, 0), span=(1, 2), flag=wx.EXPAND)
        i += 1

        self.ctlnumit = add_numeric_control(self.controls, panel2b, "numit", size1)
        gbox2b.Add(wx.StaticText(panel2b, label='Maximum # of Iterations: '), (i, 0),
                   flag=wx.ALIGN_CENTER_VERTICAL)
        gbox2b.Add(self.ctlnumit, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctladductmass = add_numeric_control(self.controls, panel2b, "adductmass", size1)
        gbox2b.Add(self.ctladductmass, (i, 1), span=(1, 1))
        gbox2b.Add(wx.StaticText(panel2b, label="Adduct Mass (Da): "), (i, 0),
                   flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        panel2b.SetSizer(gbox2b)
        gbox2b.Fit(panel2b)
        add_section_content(self.foldpanels, foldpanel2b, panel2b)

        # Panel for Peak Selection and Plotting
        foldpanel3 = self.foldpanels.AddFoldPanel(caption="Peak Selection, Extraction, and Plotting", collapsed=False,
                                                  cbstyle=style3)
        panel3 = wx.Panel(foldpanel3, -1)

        sizercontrol3 = wx.GridBagSizer(wx.VERTICAL)
        self.ctlwindow = add_numeric_control(self.controls, panel3, "peakwindow", size1)
        self.ctlthresh = add_numeric_control(self.controls, panel3, "peakthresh", size1)
        self.ctlnorm = add_choice_control(self.controls, panel3, "peaknorm", "Peak Normalization")
        self.ctlnorm2 = add_choice_control(
            self.controls, panel3, "exnorm", "Extract Normalization", selection_type=index,
            majorDimension=3, style=wx.RA_SPECIFY_COLS
        )
        self.ctlextractwindow = NumericParameterCtrl(panel3, "exwindow", size1)
        self.ctlextractthresh = NumericParameterCtrl(panel3, "exthresh", size1)

        self.ctlextract = wx.ComboBox(panel3, value="Height", choices=list(self.parent.extractchoices.values()),
                                      style=wx.CB_READONLY)
        self.ctlextract.Bind(wx.EVT_MOUSEWHEEL, self.on_mousewheel)

        self.plotbutton = wx.Button(panel3, -1, "Peak Detection/Extraction")
        self.plotbutton2 = wx.Button(panel3, -1, "Plot 2D Grids")
        self.parent.Bind(wx.EVT_BUTTON, self.pres.make2dplots, self.plotbutton2)
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_pick_peaks, self.plotbutton)
        self.integratebutton = wx.Button(panel3, -1, "Integrate Across Var1")
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_eic_integrate, self.integratebutton)

        i = 0
        sizercontrol3.Add(self.ctlwindow, (i, 1))
        sizercontrol3.Add(wx.StaticText(panel3, label="Picking Range (Da): "), (i, 0),
                          flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1
        sizercontrol3.Add(self.ctlthresh, (i, 1))
        sizercontrol3.Add(wx.StaticText(panel3, label="Picking Threshold: "), (i, 0),
                          flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        sizercontrol3.Add(self.ctlnorm, (i, 0), span=(1, 2), flag=wx.EXPAND)
        i += 1
        sizercontrol3.Add(wx.StaticText(panel3, label="How to Extract Peaks: "), (i, 0),
                          flag=wx.ALIGN_CENTER_VERTICAL)
        sizercontrol3.Add(self.ctlextract, (i, 1), span=(1, 1), flag=wx.EXPAND)
        i += 1

        sizercontrol3.Add(wx.StaticText(panel3, label="Extraction Window: "), (i, 0),
                          flag=wx.ALIGN_CENTER_VERTICAL)
        sizercontrol3.Add(self.ctlextractwindow, (i, 1), span=(1, 1))
        i += 1
        sizercontrol3.Add(wx.StaticText(panel3, label="Ext. Threshold (%): "), (i, 0),
                          flag=wx.ALIGN_CENTER_VERTICAL)
        sizercontrol3.Add(self.ctlextractthresh, (i, 1), span=(1, 1))
        i += 1

        sizercontrol3.Add(self.ctlnorm2, (i, 0), span=(1, 2), flag=wx.EXPAND)
        i += 1
        sizercontrol3.Add(self.plotbutton, (i, 0), span=(1, 2), flag=wx.EXPAND)
        i += 1
        sizercontrol3.Add(self.plotbutton2, (i, 0), span=(1, 2), flag=wx.EXPAND)
        i += 1
        sizercontrol3.Add(self.integratebutton, (i, 0), span=(1, 2), flag=wx.EXPAND)


        panel3.SetSizer(sizercontrol3)
        sizercontrol3.Fit(panel3)
        add_section_content(self.foldpanels, foldpanel3, panel3)

        # Plotting Parameters
        foldpanel3b = self.foldpanels.AddFoldPanel(caption="Additional Plotting Parameters", collapsed=True,
                                                   cbstyle=style3b)
        panel3b = wx.Panel(foldpanel3b, -1)

        gbox3b = wx.GridBagSizer(wx.VERTICAL)

        self.ctl2dcm = wx.ComboBox(panel3b, wx.ID_ANY, style=wx.CB_READONLY)
        self.ctlpeakcm = wx.ComboBox(panel3b, wx.ID_ANY, style=wx.CB_READONLY)
        self.ctlspeccm = wx.ComboBox(panel3b, wx.ID_ANY, style=wx.CB_READONLY)
        self.ctl2dcm.Bind(wx.EVT_MOUSEWHEEL, self.on_mousewheel)
        self.ctlpeakcm.Bind(wx.EVT_MOUSEWHEEL, self.on_mousewheel)
        self.ctlspeccm.Bind(wx.EVT_MOUSEWHEEL, self.on_mousewheel)
        self.parent.Bind(wx.EVT_COMBOBOX, self.on_spectra_color_change, self.ctlspeccm)

        # for mp in self.config.cmaps2:
        #    self.ctl2dcm.Append(mp)
        # for mp in self.config.cmaps:
        #    self.ctlpeakcm.Append(mp)
        #    self.ctlspeccm.Append(mp)
        self.ctl2dcm.AppendItems(self.config.cmaps2)
        self.ctlpeakcm.AppendItems(self.config.cmaps)
        self.ctlspeccm.AppendItems(self.config.cmaps)
        add_colormap_controls(self.controls, self.ctl2dcm, self.ctlpeakcm, self.ctlspeccm)

        i = 0
        gbox3b.Add(wx.StaticText(panel3b, label='2D Color Map: '), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        gbox3b.Add(self.ctl2dcm, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1
        gbox3b.Add(wx.StaticText(panel3b, label='Peaks Color Map: '), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        gbox3b.Add(self.ctlpeakcm, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1
        gbox3b.Add(wx.StaticText(panel3b, label='Spectra Color Map: '), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        gbox3b.Add(self.ctlspeccm, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctldiscrete = add_checkbox_control(self.controls, panel3b, "discreteplot", "Discrete Plot")
        gbox3b.Add(self.ctldiscrete, (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        self.ctlpublicationmode = add_checkbox_control(self.controls, panel3b, "publicationmode", "Publication Mode")
        gbox3b.Add(self.ctlpublicationmode, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1
        self.ctlnormpeakthresh = add_checkbox_control(self.controls, panel3b, "normthresh", "Normalize Peak Picking Threshold")
        gbox3b.Add(self.ctlnormpeakthresh, (i, 0), span=(1, 2), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlthresh2 = add_numeric_control(self.controls, panel3b, "peakplotthresh", size1)
        self.ctlsep = add_numeric_control(self.controls, panel3b, "separation", size1)
        gbox3b.Add(wx.StaticText(panel3b, label="Marker Threshold: "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        gbox3b.Add(self.ctlthresh2, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1
        gbox3b.Add(wx.StaticText(panel3b, label="Species Separation: "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        gbox3b.Add(self.ctlsep, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        # sb2 = wx.StaticBox(panel3b, label='Integration Range')
        # sbs2 = wx.StaticBoxSizer(sb2, orient=wx.HORIZONTAL)
        # self.ctlintlb = wx.TextCtrl(panel3b, value='', size=(75, -1))
        # self.ctlintub = wx.TextCtrl(panel3b, value='', size=(75, -1))
        # sbs2.Add(self.ctlintlb, flag=wx.LEFT | wx.EXPAND, border=5)
        # sbs2.Add(wx.StaticText(panel3b, label=' to '), 0, flag=wx.EXPAND)
        # sbs2.Add(self.ctlintub, flag=wx.LEFT | wx.EXPAND, border=5)
        # sbs2.Add(wx.StaticText(panel3b, label=' Da '), 0, flag=wx.EXPAND)
        # gbox3b.Add(sbs2, (i, 0), span=(1, 2), flag=wx.EXPAND)
        # i += 1

        sb3 = wx.StaticBox(panel3b, label='Limits on # of Spectra')
        sbs3 = wx.StaticBoxSizer(sb3, orient=wx.HORIZONTAL)
        self.ctlcrossover = add_numeric_control(self.controls, sb3, META_PLOT_CROSSOVER, (75, -1))
        self.ctlnumtot = add_numeric_control(self.controls, sb3, META_PLOT_TOTAL, (75, -1))
        sbs3.Add(wx.StaticText(sb3, label='If over'), 0, flag=wx.EXPAND)
        sbs3.Add(self.ctlcrossover, flag=wx.LEFT | wx.EXPAND, border=5)
        sbs3.Add(wx.StaticText(sb3, label=' plot only'), 0, flag=wx.EXPAND)
        sbs3.Add(self.ctlnumtot, flag=wx.LEFT | wx.EXPAND, border=5)
        gbox3b.Add(sbs3, (i, 0), span=(1, 2), flag=wx.EXPAND)
        i += 1

        self.replotbutton = wx.Button(panel3b, -1, "Replot")
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_replot, self.replotbutton)
        gbox3b.Add(self.replotbutton, (i, 0), span=(1, 1), flag=wx.EXPAND)

        self.compositebutton = wx.Button(panel3b, -1, "Plot Composite")
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_plot_composite, self.compositebutton)
        gbox3b.Add(self.compositebutton, (i, 1), span=(1, 1), flag=wx.EXPAND)

        panel3b.SetSizer(gbox3b)
        gbox3b.Fit(panel3b)
        add_section_content(self.foldpanels, foldpanel3b, panel3b)

        bright = 250
        foldpanel1.SetBackgroundColour(wx.Colour(bright, bright, 255))

        foldpanel2.SetBackgroundColour(wx.Colour(255, 255, bright))
        foldpanel2b.SetBackgroundColour(wx.Colour(255, 255, bright))
        foldpanel2a.SetBackgroundColour(wx.Colour(255, 255, bright))

        foldpanel3.SetBackgroundColour(wx.Colour(255, bright, bright))
        foldpanel3b.SetBackgroundColour(wx.Colour(255, bright, bright))

        sizercontrol.SetMinSize((250 + self.config.imflag * 10, 0))

        # Add to sizer and setup
        sizercontrolscrolled = wx.BoxSizer(wx.VERTICAL)
        sizercontrolscrolled.Add(self.foldpanels, 1, wx.EXPAND)
        self.scrolledpanel.SetSizer(sizercontrolscrolled)
        sizercontrolscrolled.Fit(self.scrolledpanel)

        # Add to top control sizer
        sizercontrol.Add(self.scrolledpanel, 1, wx.EXPAND)

        # Bottom Buttons
        buttonsizer2 = wx.BoxSizer(wx.HORIZONTAL)
        bsize = (45, 25)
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

        # Add to top control sizer
        #sizercontrol.Add(self.foldpanels, 1, wx.EXPAND)
        #self.SetSizer(sizercontrol)
        #sizercontrol.Fit(self)

        # Set top sizer
        self.SetSizer(sizercontrol)
        sizercontrol.Fit(self)

        # Add remaining things
        self.setup_tool_tips()
        self.bind_changes()

    def import_config_to_gui(self):
        """
        Imports parameters from the config object to the GUI.
        :return: None
        """
        self.Freeze()
        self.update_flag = False
        if self.config.batchflag == 0:
            for control in self.controls:
                control.load(self.config)
            if self.chrom_mode:
                self.ctlUCtype.SetSelection(self.config.UCtype if self.config.UCtype in (0, 1) else 0)
                self.on_uctype()
                self.update_doubledec_kernel_button()
            self.ctlmasslistflag.SetValue(self.config.mfileflag)
            # self.subtypectl.SetSelection(int(self.config.subtype))
            # self.ctlsmooth.SetValue(str(self.config.smooth))
            # self.ctlaccelvolt.SetValue(str(self.config.detectoreffva))
            self.ctlmanualassign.SetValue(self.config.manualfileflag)
            # self.ctlbintype.SetSelection(int(self.config.linflag))

            self.ctlextractwindow.load(self.config)
            self.ctlextractthresh.load(self.config)
            self.ctlextract.SetSelection(self.config.exchoice)

            self.ctlnegmode.SetValue(bool(self.config.adductmass < 0))


            # try:
            #     x = float(self.config.integratelb)
            #     y = float(self.config.integrateub)
            #     self.ctlintlb.SetValue(str(x))
            #     self.ctlintub.SetValue(str(y))
            # except (ValueError, TypeError):
            #     self.ctlintlb.SetValue("")
            #     self.ctlintub.SetValue("")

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
                self.config.msig = float(self.config.msig)
                if self.config.msig > 0:
                    self.parent.SetStatusText(
                        "Oligomer Blur Mass: " + str(self.config.molig) + " Std Dev: " + str(self.config.msig),
                        number=4)
                else:
                    self.parent.SetStatusText(" ", number=4)
            except:
                self.parent.SetStatusText(" ", number=4)
        # If the batchflag is not 1, it will import the data range as well
        if self.config.batchflag != 1:
            self.ctlminmz.load(self.config)
            self.ctlmaxmz.load(self.config)
        self.update_flag = True
        try:
            self.update_quick_controls()
        except Exception as e:
            print("Error updating quick controls", e)
        self.Thaw()

    def export_gui_to_config(self, e=None):
        """
        Exports parameters from the GUI to the config object.
        :return: None
        """
        controls = (*self.controls, self.ctlminmz, self.ctlmaxmz, self.ctlextractwindow, self.ctlextractthresh)
        save_parameter_controls((self.config, controls), defaults=self.parameter_defaults)
        # self.config.smooth = ud.string_to_value(self.ctlsmooth.GetValue())
        # self.config.subtype = self.subtypectl.GetSelection()
        if self.chrom_mode:
            self.config.UCtype = self.ctlUCtype.GetSelection()
        self.config.mfileflag = int(self.ctlmasslistflag.GetValue())
        # self.config.detectoreffva = ud.string_to_value(self.ctlaccelvolt.GetValue())
        # self.config.integratelb = ud.string_to_value(self.ctlintlb.GetValue())
        # self.config.integrateub = ud.string_to_value(self.ctlintub.GetValue())

        self.config.manualfileflag = int(self.ctlmanualassign.GetValue())
        # self.config.linflag = self.ctlbintype.GetSelection()
        if self.config.mzbins == 0:
            self.config.linflag = 2
            # self.ctlbintype.SetSelection(int(self.config.linflag))

        self.config.exchoice = self.ctlextract.GetSelection()

        apply_adduct_polarity(self.config, self.ctladductmass, self.ctlnegmode.GetValue())

        try:
            if self.config.minmz is None and not ud.isempty(self.pres.eng.data.spectra[0].rawdata):
                self.config.minmz = float(np.amin(self.pres.eng.data.spectra[0].rawdata[:, 0]))
            if self.config.maxmz is None and not ud.isempty(self.pres.eng.data.spectra[0].rawdata):
                self.config.maxmz = float(np.amax(self.pres.eng.data.spectra[0].rawdata[:, 0]))
        except:
            self.config.minmz = 0.0
            self.config.maxmz = 1000000.0

        try:
            self.config.msig = float(self.config.msig)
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
        if self.chrom_mode:
            self.ctldtsig.SetToolTip(wx.ToolTip(
                "Chromatographic peak FWHM in the selected units for coupled UniChrom deconvolution."))
            self.ctlUCtype.SetToolTip(wx.ToolTip(
                "Use scan positions or retention times stored with each spectrum."))
            self.ctlUClineardecon.SetToolTip(wx.ToolTip(
                "Use the faster linear-grid FFT solver. Uncheck to deconvolve each processed nonlinear m/z axis directly."))
        self.plotbutton.SetToolTip(wx.ToolTip("Pick peaks and plot. (Ctrl+P)"))
        # self.plotbutton2.SetToolTip(wx.ToolTip("Plot individual peak species in m/z. (Ctrl+K)"))
        self.ctlmasslistflag.SetToolTip(wx.ToolTip(
            "Limit deconvolution to specific masses +/- some window.\nDefine in Tools>Oligomer and Mass Tools."))
        self.rununidec.SetToolTip(wx.ToolTip("Write Configuration File, Run UniDec, and Plot Results. (Ctrl+R)"))
        # self.ctlsmooth.SetToolTip(wx.ToolTip("Gaussian smooth sigma in units of data point number."))
        self.ctldatareductionpercent.SetToolTip(
            wx.ToolTip(
                "Reduces the amount of data by removing everything below a threshold.\nSets the threshold based on this percentage of data to remove."))
        self.ctlbuff.SetToolTip(wx.ToolTip(
            "Background subtraction: Width of smoothing for curved background"
            "\nSmaller values will give more aggressive subtraction."))
        self.dataprepbutton.SetToolTip(
            wx.ToolTip("Subtract, linearize, smooth, threshold, and write data to file. (Ctrl+D)"))
        # self.ctlaccelvolt.SetToolTip(
        #    wx.ToolTip("QToF Acceleration Voltage: When set, will correct data for detector efficiency"))

        self.ctlorbimode.SetToolTip(wx.ToolTip("Scale the intensity by dividing by the charge state"))
        self.ctlmanualassign.SetToolTip(wx.ToolTip("Use manual assignments. See Tools>Manual Assignment"))
        # self.ctlbintype.SetToolTip(wx.ToolTip(
        #    "Sets how to bin the data\nValue set by above with Bin Every\nLinear bins with linear m/z axis\nLinear Resolution bins with m/z axis that has a constant resolution\nNonlinear merges adjacent data points\nInterpolation uses the same axes but with interpolation instead of integration"))
        # self.ctlintlb.SetToolTip(wx.ToolTip(
        #     "Controls range for integration.\nDefault is +/- Peak Detection Window."
        #     "\nUses these boxes to manually set - and +"))
        # self.ctlintub.SetToolTip(wx.ToolTip(
        #     "Controls range for integration.\nDefault is +/- Peak Detection Window."
        #     "\nUses these boxes to manually set - and +"))
        self.ctlcrossover.SetToolTip(wx.ToolTip(
            "When the number of spectra exceeds this value, only a subset of plots will be displayed."
            "\nThis greatly improves speed for very large data sets."))
        self.ctlnumtot.SetToolTip(wx.ToolTip(
            "When the max number of plots is reached, plot this many representative spectra."
            "\nThis greatly improves speed for very large data sets."))
        self.replotbutton.SetToolTip(wx.ToolTip("Replot some of the plots. (Ctrl+N)"))
        self.compositebutton.SetToolTip(
            wx.ToolTip("Plot composite of simulated spectra from selected peaks. (Ctrl+C)"))
        self.openbutton.SetToolTip(wx.ToolTip("Open .txt or .mzML file (Ctrl+O)"))
        self.procbutton.SetToolTip(wx.ToolTip("Process Data (Ctrl+D)"))
        self.udbutton.SetToolTip(wx.ToolTip("Run UniDec (Ctrl+R)"))
        self.ppbutton.SetToolTip(wx.ToolTip("Pick Peaks (Ctrl+P)"))
        self.autobutton.SetToolTip(wx.ToolTip("Process Data, Run UniDec, Pick Peaks (Ctrl+E)"))
        self.ctlnorm2.SetToolTip(wx.ToolTip(
            "Sets normalization of extraction.\nMaximum will normalize so that the maximum value of a timepoint is 100%."
            "\nSum will normalize so that the sum of all peaks of a timepoint is 100%."
            "\nPeak Max sets each peak's intensity to 100% (useful for measuring decay rates)."
            "\nPeak Sum sets the sum of each peak to 100%."
            "\n"))
        self.ctlextractwindow.SetToolTip(wx.ToolTip(
            "Sets window required for some extraction methods.\nFull window is +/- value."
            "\nExtraction methods that require window are marked in tooltip with Y=Yes, M=Maybe, N=No."))
        self.ctlextractthresh.SetToolTip(wx.ToolTip(
            "Sets threshold for area and center of mass extraction methods in percent relative to the maximum"))
        self.ctlextract.SetToolTip(wx.ToolTip(
            "Sets type of extraction.\nHeight: Intensity at exact value (N)"
            "\nLocal Max: Nearest maximum either within window or simple hill climbing (M)"
            "\nArea: Integral under the window (Y)"
            "\nCenter of Mass: centroid of the intensity distribution within window (Y)"
            "\nLocal Max Position: Position of local maximum (Y)"
            "\nCenter of Mass 50%: Centroid of intensity over 50% threshold (Y)"
            "\nCenter of Mass 10%: Centroid of intenisty of 10% threshold (Y)"))
        self.ctlmsmoothcheck.SetToolTip(
            wx.ToolTip("Select whether to assume a smooth distribution spaced by a known mass difference"))
        self.ctlzsmoothcheck.SetToolTip(
            wx.ToolTip("Select whether to assume a smooth charge state distribution"))
        self.ctlpeakwidthcheck.SetToolTip(
            wx.ToolTip("Select whether to incorporated the automatic peak width in deconvolution"))
        self.ctlpselect.SetToolTip(wx.ToolTip(
            "Select whether to smooth nearby data points to have similar charge assignments"))
        self.ctlbselect.SetToolTip(wx.ToolTip(
            "Select whether to suppress deconvolution artifacts"))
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

    def update_doubledec_kernel_button(self):
        has_kernel = np.size(self.config.kerneldata) > 0
        self.doubledec_kernel_button.SetLabel("Replace Kernel..." if has_kernel else "Open Kernel...")
        if has_kernel:
            name = Path(self.config.kernel).name if self.config.kernel else "Embedded project kernel"
            self.doubledec_kernel_button.SetToolTip(name)
        else:
            self.doubledec_kernel_button.SetToolTip("Open a text file with mass and intensity columns.")

    def on_open_doubledec_kernel(self, e):
        path = FileDialogs.open_file_dialog(
            message="Select a DoubleDec mass kernel", file_types="Mass spectra (*.txt;*.dat)|*.txt;*.dat|All files|*.*"
        )
        if not path:
            return
        try:
            kernel = np.loadtxt(path, ndmin=2)
            if (kernel.shape[1] != 2 or not np.isfinite(kernel).all() or
                    not np.all(np.diff(kernel[:, 0]) > 0) or
                    np.any(kernel[:, 1] < 0) or not np.any(kernel[:, 1] > 0)):
                raise ValueError("Expected two columns with increasing mass and nonnegative intensity, "
                                 "including at least one positive intensity.")
        except (OSError, ValueError) as error:
            wx.MessageBox(str(error), "Invalid DoubleDec Kernel", wx.OK | wx.ICON_ERROR, parent=self.parent)
            return
        self.config.kernel = path
        self.config.kerneldata = kernel
        self.update_doubledec_kernel_button()

    def on_z_smooth(self, e):
        value = self.ctlzsmoothcheck.Get3StateValue()
        if value == 1:
            self.ctlzzsig.SetValue("1")
        elif value == 0:
            self.ctlzzsig.SetValue("0")
        self.export_gui_to_config()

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

    def on_uctype(self, e=None):
        time_mode = self.ctlUCtype.GetSelection() == 1
        self.ctlUClineardecon.Enable(not time_mode)
        if time_mode:
            self.ctlUClineardecon.SetValue(False)
        if e is not None:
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
            if i ==0:
                self.foldpanels.Expand(fp)
            else:
                self.foldpanels.Collapse(fp)
        pass

    def on_expand_yellow(self, e=None):
        num = self.foldpanels.GetCount()
        for i in range(0, num):
            fp = self.foldpanels.GetFoldPanel(i)
            if i in [1, 2,3]:
                self.foldpanels.Expand(fp)
            else:
                self.foldpanels.Collapse(fp)
        pass

    def on_expand_red(self, e=None):
        num = self.foldpanels.GetCount()
        for i in range(0, num):
            fp = self.foldpanels.GetFoldPanel(i)
            if i in [5, 4]:
                self.foldpanels.Expand(fp)
            else:
                self.foldpanels.Collapse(fp)
        pass

    def on_expand_main(self, e=None):
        num = self.foldpanels.GetCount()
        for i in range(0, num):
            fp = self.foldpanels.GetFoldPanel(i)
            if i in [0, 1, 2, 4]:
                self.foldpanels.Expand(fp)
            else:
                self.foldpanels.Collapse(fp)
        pass

    def on_spectra_color_change(self, e):
        value = str(self.ctlspeccm.GetStringSelection())
        if value != self.config.spectracmap:
            self.export_gui_to_config()
            self.pres.recolor_spectra()
            print("Switch Spectra Color Map:", value)

    def bind_changes(self, e=None):
        self.parent.Bind(wx.EVT_TEXT, self.update_quick_controls, self.ctlzzsig)
        self.parent.Bind(wx.EVT_TEXT, self.update_quick_controls, self.ctlmsig)
        self.parent.Bind(wx.EVT_TEXT, self.update_quick_controls, self.ctlmzsig)
        self.parent.Bind(wx.EVT_RADIOBOX, self.update_quick_controls, self.ctlpsfun)
        if self.config.imflag == 0:
            self.parent.Bind(wx.EVT_TEXT, self.update_quick_controls, self.ctlbeta)
            self.parent.Bind(wx.EVT_TEXT, self.update_quick_controls, self.ctlpsig)

    def on_mousewheel(self, e):
        pass

    def update_quick_controls(self, e=None):
        if self.update_flag:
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
