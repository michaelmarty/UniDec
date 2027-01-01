"""Settings panel for the IsoDec window."""

from operator import index

import wx
import wx.lib.agw.foldpanelbar as fpb
from unidec.modules.gui_elements.fold_panels import add_section_content, caption_style
import time
import wx.lib.scrolledpanel as scrolled
from unidec.modules.gui_elements.parameter_controls import (
    ColormapControls, NumericParameterCtrl, add_checkbox_control, add_choice_control, add_numeric_control,
    apply_adduct_polarity, save_parameter_controls,
)
from unidec.modules.isodec_config import IsoDecConfig
from unidec.modules.unidec_parameters import PEAK_THRESHOLD_SPEC


_ISODEC_SPECS = {spec.attribute: spec for spec in IsoDecConfig.parameters}


def _flag_is_one(value):
    return bool(value == 1)


class MainControls(wx.Panel):  # scrolled.ScrolledPanel):
    # noinspection PyMissingConstructor
    def __init__(self, parent, config, pres, panel):
        super(wx.Panel, self).__init__(panel)
        self.parent = parent
        self.config = config
        self.pres = pres
        self.backgroundchoices = self.config.backgroundchoices
        self.update_flag = True
        self.controls = []
        self.isodec_controls = []

        # ..........................
        #
        # Sizers for Controls
        #
        # .............................
        sizercontrol = wx.BoxSizer(wx.VERTICAL)

        # Setting up main fold controls
        self.scrolledpanel = scrolled.ScrolledPanel(self, style=wx.ALL | wx.EXPAND)
        self.scrolledpanel.SetupScrolling()

        self.runallbutton = wx.Button(self, -1, "Run All", size=wx.Size(250, 25))
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_run_all, self.runallbutton)
        self.runallbutton.SetToolTip(wx.ToolTip("Run all steps and match the sequence when provided."))
        sizercontrol.Add(self.runallbutton, 0, wx.ALIGN_LEFT | wx.ALL, 5)

        size1 = wx.Size(75, -1)
        self.foldpanels = fpb.FoldPanelBar(self.scrolledpanel, -1, size=(250, 800), agwStyle=fpb.FPB_VERTICAL)
        self.foldpanels.Freeze()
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
        self.fullbutton.SetToolTip(wx.ToolTip("Set m/z range to full data range"))

        # self.ctlbackcheck = wx.CheckBox(panel1, label="Use Background Subtraction", style=wx.CHK_3STATE)
        # self.parent.Bind(wx.EVT_CHECKBOX, self.on_backcheck, self.ctlbackcheck)
        # sizercontrol1.Add(self.ctlbackcheck, (i, 0), span=(1, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        # i += 1
        # self.ctlbackcheck.SetToolTip(wx.ToolTip("Select to use background subtraction"))

        self.ctlcentroided = add_checkbox_control(self.controls, panel1, "centroided", "Data is Centroided")
        sizercontrol1.Add(self.ctlcentroided, (i, 0), span=(1, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1
        self.ctlcentroided.SetToolTip(wx.ToolTip("Select if data is already centroided"))

        self.dataprepbutton = wx.Button(panel1, -1, "Process Data")
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_dataprep_button, self.dataprepbutton)
        sizercontrol1.Add(self.dataprepbutton, (i, 0), span=(1, 2), flag=wx.EXPAND)
        i += 1
        self.dataprepbutton.SetToolTip(
            wx.ToolTip("Subtract, linearize, smooth, threshold data."))

        panel1.SetSizer(sizercontrol1)
        sizercontrol1.Fit(panel1)
        add_section_content(self.foldpanels, foldpanel1, panel1)

        # Panel for Additional Data Processing Parameters
        foldpanel1b = self.foldpanels.AddFoldPanel(caption="Additional Data Processing Parameters", collapsed=True,
                                                   cbstyle=style1b)
        panel1b = wx.Panel(foldpanel1b, -1)
        gbox1b = wx.GridBagSizer(wx.VERTICAL)
        i = 0


        self.ctlbuff = add_numeric_control(
            self.isodec_controls, panel1b, _ISODEC_SPECS["background_subtraction"], size1,
            tooltip="Background subtraction parameters. Width of smoothed background"
        )
        gbox1b.Add(wx.StaticText(panel1b, label="Background Subtraction: "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        gbox1b.Add(self.ctlbuff, (i, 1))
        i += 1

        self.ctlintthresh = add_numeric_control(
            self.controls, panel1b, "intthresh", size1,
            tooltip="Set intensity threshold. Data points below threshold are excluded from deconvolution."
        )
        gbox1b.Add(self.ctlintthresh, (i, 1), span=(1, 1))
        gbox1b.Add(wx.StaticText(panel1b, label="Intensity Threshold: "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1
        self.ctlintthresh.SetToolTip(
            wx.ToolTip("Set intensity threshold. Data points below threshold are excluded from deconvolution."))

        self.ctldatareductionpercent = add_numeric_control(self.controls, panel1b, "reductionpercent", size1)
        gbox1b.Add(self.ctldatareductionpercent, (i, 1), span=(1, 1))
        gbox1b.Add(wx.StaticText(panel1b, label="Data Reduction (%): "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctldatanorm = add_checkbox_control(self.controls, panel1b, "datanorm", "Normalize Data")
        self.ctldatanorm.SetValue(True)
        gbox1b.Add(self.ctldatanorm, (i, 0), span=(1, 2))
        i += 1
        gbox1b.Add(wx.StaticText(panel1b, label=" "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)

        panel1b.SetSizer(gbox1b)
        gbox1b.Fit(panel1b)

        self.foldpanels.AddFoldPanelWindow(foldpanel1b, panel1b, fpb.FPB_ALIGN_WIDTH)
        i = 0

        # Panel for unidec Parameters
        foldpanel2 = self.foldpanels.AddFoldPanel(caption="UniDec Parameters", collapsed=False, cbstyle=style2)
        panel2 = wx.Panel(foldpanel2, -1)
        sizercontrol2 = wx.GridBagSizer(wx.VERTICAL)

        self.ctlmassbins = add_numeric_control(self.controls, panel2, "massbins", size1)
        sizercontrol2.Add(self.ctlmassbins, (i, 1), span=(1, 2))
        sizercontrol2.Add(wx.StaticText(panel2, label="Mass Bin Size (Da): "), (i, 0),
                          flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.rununidec = wx.Button(panel2, -1, "Run IsoDec")
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_unidec_button, self.rununidec)
        sizercontrol2.Add(self.rununidec, (i, 0), span=(1, 2), flag=wx.EXPAND)
        i += 1
        self.rununidec.SetToolTip(wx.ToolTip("Run IsoDec on the current data"))

        sizercontrol2.Add(wx.StaticText(panel2, label="Export type(s): "), (i, 0))
        i += 1

        self.ctlexportmsalign = add_checkbox_control(
            self.isodec_controls, panel2, _ISODEC_SPECS["write_msalign"], ".msalign", load_type=_flag_is_one
        )
        sizercontrol2.Add(self.ctlexportmsalign, (i, 0), span=(1, 1))
        self.ctlexportmsalign.SetToolTip(wx.ToolTip("Export the results to msalign format\n"
                                                    "Will be saved in unidecfilesfolder\n"
                                                    "To open, select Advanced > Open Saved File Directory"))

        self.ctlexporttsv = add_checkbox_control(
            self.isodec_controls, panel2, _ISODEC_SPECS["write_tsv"], ".tsv", load_type=_flag_is_one
        )
        sizercontrol2.Add(self.ctlexporttsv, (i, 1), span=(1, 1))
        i += 1
        self.ctlexporttsv.SetToolTip(wx.ToolTip("Export the results to TSV format\n"
                                                "Will be saved in unidecfilesfolder\n"
                                                "To open, select Advanced > Open Saved File Directory"))

        sizercontrol2.Add(wx.StaticText(panel2, label="Additional Export Options:"), (i,0))
        i+=1

        self.ctlreportmultiplemonos = add_checkbox_control(
            self.isodec_controls, panel2, _ISODEC_SPECS["report_multiple_monoisos"],
            "Report Multiple Monoisotopic Masses?", load_type=_flag_is_one
        )
        sizercontrol2.Add(self.ctlreportmultiplemonos, (i,0), span=(1,2))

        self.ctlreportmultiplemonos.SetToolTip(wx.ToolTip("If checked, all monoisotopics passing filtering\n"
                                                          "criteria will be written to selected output types."))
        i+=1

        self.ctlwrite_noprec_scans = add_checkbox_control(
            self.isodec_controls, panel2, _ISODEC_SPECS["write_scans_without_precs"],
            "Write Scans without Precursors?", load_type=_flag_is_one
        )
        sizercontrol2.Add(self.ctlwrite_noprec_scans, (i,0), span=(1,2))
        self.ctlwrite_noprec_scans.SetToolTip(wx.ToolTip("If checked, scans without precursors\n"
                                                         "will be written to MsAlign.\n"
                                                         "Should be checked for single scans!"))
        i+=1

        panel2.SetSizer(sizercontrol2)
        sizercontrol2.Fit(panel2)
        add_section_content(self.foldpanels, foldpanel2, panel2)

        # Panel for Additional Restraints
        foldpanel2b = self.foldpanels.AddFoldPanel(caption="Additional Deconvolution Parameters", collapsed=True,
                                                   cbstyle=style2b)
        panel2b = wx.Panel(foldpanel2b, -1)
        gbox2b = wx.GridBagSizer(wx.VERTICAL)

        i = 0

        # Ctrl for css_thresh
        self.ctlccsthresh = add_numeric_control(
            self.isodec_controls, panel2b, _ISODEC_SPECS["css_thresh"], size1,
            tooltip="Cosine score threshold for deconvolution"
        )
        gbox2b.Add(self.ctlccsthresh, (i, 1))
        gbox2b.Add(wx.StaticText(panel2b, label="Cosine Score Threshold: "), (i, 0),
                   flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        # Ctrl for matchtol
        self.ctlmatchtol = add_numeric_control(
            self.isodec_controls, panel2b, _ISODEC_SPECS["matchtol"], size1,
            tooltip="Match tolerance for deconvolution in ppm"
        )
        gbox2b.Add(self.ctlmatchtol, (i, 1))
        gbox2b.Add(wx.StaticText(panel2b, label="Match Tolerance (ppm): "), (i, 0),
                   flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlnumit = add_numeric_control(
            self.isodec_controls, panel2b, _ISODEC_SPECS["knockdown_rounds"], size1,
            tooltip="Number of knockdown rounds used in deconvolution",
            display_type=int
        )
        gbox2b.Add(wx.StaticText(panel2b, label='Knockdown Rounds: '), (i, 0),
                   flag=wx.ALIGN_CENTER_VERTICAL)
        gbox2b.Add(self.ctlnumit, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        # Ctrl for maxshift
        self.ctlmaxshift = add_numeric_control(
            self.isodec_controls, panel2b, _ISODEC_SPECS["maxshift"], size1,
            tooltip="Maximum monoisotopic shift for deconvolution",
            display_type=int
        )
        gbox2b.Add(self.ctlmaxshift, (i, 1))
        gbox2b.Add(wx.StaticText(panel2b, label="Max Monoisotopic Shift (#): "), (i, 0),
                   flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctladductmass = add_numeric_control(self.isodec_controls, panel2b, "adductmass", size1)
        gbox2b.Add(self.ctladductmass, (i, 1), span=(1, 1))
        gbox2b.Add(wx.StaticText(panel2b, label="Adduct Mass (Da): "), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlnegmode = wx.CheckBox(panel2b, label="Negative Mode")
        gbox2b.Add(self.ctlnegmode, (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        self.parent.Bind(wx.EVT_CHECKBOX, self.export_gui_to_config, self.ctlnegmode)
        self.ctlavgpeakmasses = add_checkbox_control(
            self.isodec_controls, panel2b, _ISODEC_SPECS["avgpeakmasses"], "Average Mass", load_type=index
        )
        gbox2b.Add(self.ctlavgpeakmasses, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        self.parent.Bind(wx.EVT_CHECKBOX, self.export_gui_to_config, self.ctlavgpeakmasses)

        i += 1
        self.ctlnegmode.SetToolTip(wx.ToolTip("Set the mode to negative ion mode"))
        self.ctlavgpeakmasses.SetToolTip(wx.ToolTip("Plot average peak masses"))

        label = wx.StaticText(panel2b, label="Deconvolution Type: ")
        gbox2b.Add(label, (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        self.ctltypelist = wx.ComboBox(panel2b, wx.ID_ANY, style=wx.CB_READONLY)
        self.ctltypelist.Set(["None", "Rna", "Peptide"])
        gbox2b.Add(self.ctltypelist, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        self.parent.Bind(wx.EVT_COMBOBOX, self.export_gui_to_config, self.ctltypelist)
        self.ctltypelist.SetToolTip(wx.ToolTip("Type of molecule used to model the isotope distributions"))
        i+=1



        self.ctlphaseres = wx.RadioBox(panel2b, label="Priority:", choices=["Speed", "Accuracy"])
        gbox2b.Add(self.ctlphaseres, (i, 0), span=(1, 2), flag=wx.EXPAND)
        self.ctlphaseres.SetToolTip(wx.ToolTip(
            "Set the priority of speed vs accuracy in the deconvolution algorithm. "
            "Speed is 4-bin and Accuracy is 8-bin."))
        i += 1

        # Ctrl for data encoding threshold
        self.ctlencodingthresh = add_numeric_control(
            self.isodec_controls, panel2b, _ISODEC_SPECS["datathreshold"], size1,
            tooltip="Data encoding threshold for deconvolution. Relative intensities below this will not be encoded."
        )
        gbox2b.Add(self.ctlencodingthresh, (i, 1))
        gbox2b.Add(wx.StaticText(panel2b, label="Data Encoding Threshold: "), (i, 0),
                   flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1
        self.ctlencodingthresh.SetToolTip(wx.ToolTip("Data encoding threshold for deconvolution. "
                                                     "Relative intensities below this will not be encoded."))

        # Ctrl for mzwindow around peaks
        self.ctlmzwindowlb = add_numeric_control(
            self.controls, panel2b, "integratelb", size1,
            tooltip="Lower m/z for range below peak to be encoded for prediction."
        )
        self.ctlmzwindowub = add_numeric_control(
            self.controls, panel2b, "integrateub", size1,
            tooltip="Upper m/z for range above peak to be encoded for prediction."
        )

        gbox2b.Add(self.ctlmzwindowlb, (i, 1))
        gbox2b.Add(wx.StaticText(panel2b, label="m/z Window Lower (Th): "), (i, 0),
                   flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1
        gbox2b.Add(self.ctlmzwindowub, (i, 1))
        gbox2b.Add(wx.StaticText(panel2b, label="m/z Window Upper (Th): "), (i, 0),
                   flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlwindow = add_numeric_control(
            self.isodec_controls, panel2b, _ISODEC_SPECS["peakwindow"], size1,
            tooltip="Peak detection window. Peak must be maximum in a +/- number of data points. Integer.",
            display_type=int, parser=int
        )
        self.ctlthresh = add_numeric_control(
            self.isodec_controls, panel2b, _ISODEC_SPECS["peakthresh"], size1,
            tooltip=PEAK_THRESHOLD_SPEC.tooltip
        )
        gbox2b.Add(self.ctlwindow, (i, 1))
        gbox2b.Add(wx.StaticText(panel2b, label="Peak Detection Window (#): "), (i, 0),
                   flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1
        gbox2b.Add(self.ctlthresh, (i, 1))
        gbox2b.Add(wx.StaticText(panel2b, label="Peak Detection Threshold: "), (i, 0),
                   flag=wx.ALIGN_CENTER_VERTICAL)
        self.ctlwindow.SetToolTip(
            wx.ToolTip("Peak detection window. Peak must be maximum in a +/- number of data points. Integer."))

        i += 1
        # Check box for Minus 1 as Zero
        self.ctlminusone = add_checkbox_control(
            self.isodec_controls, panel2b, _ISODEC_SPECS["minusoneaszero"], "-1 as 0", load_type=index
        )
        gbox2b.Add(self.ctlminusone, (i, 0), span=(1, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        self.ctlminusone.SetToolTip(wx.ToolTip("Set to treat the -1 isotope position as 0 in the matching score.\n Helps avoid unwanted shifts on small things"))

        # Check box for Verbose
        self.ctlverbose = add_checkbox_control(self.controls, panel2b, "verbose", "Verbose", load_type=index)
        gbox2b.Add(self.ctlverbose, (i, 1), span=(1, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        self.ctlverbose.SetToolTip(wx.ToolTip("Set to print verbose output during deconvolution.\n"))

        panel2b.SetSizer(gbox2b)
        gbox2b.Fit(panel2b)
        add_section_content(self.foldpanels, foldpanel2b, panel2b)

        # Panel for Peak Selection and Plotting
        foldpanel3 = self.foldpanels.AddFoldPanel(caption="Peak Selection and Plotting", collapsed=False,
                                                  cbstyle=style3)
        panel3 = wx.Panel(foldpanel3, -1)

        sizercontrol3 = wx.GridBagSizer(wx.VERTICAL)

        self.ctlnorm = add_choice_control(self.controls, panel3, "peaknorm", "Peak Normalization")
        sizercontrol3.Add(self.ctlnorm, (0, 0), span=(1, 2), flag=wx.EXPAND)

        self.plotbutton2 = wx.Button(panel3, -1, "Plot Peaks")
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_plot_peaks, self.plotbutton2)
        sizercontrol3.Add(self.plotbutton2, (1, 0), span=(1, 2), flag=wx.EXPAND)

        self.plotbutton2.SetToolTip(wx.ToolTip("Mark the peaks with symbols on the plots"))

        self.plotbutton1 = wx.Button(panel3, -1, "Plot Isotope Dists")
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_plot_dists, self.plotbutton1)
        sizercontrol3.Add(self.plotbutton1, (2, 0), span=(1, 2), flag=wx.EXPAND)
        self.plotbutton1.SetToolTip(wx.ToolTip("Plot the isotope distribution of peaks"))

        panel3.SetSizer(sizercontrol3)
        sizercontrol3.Fit(panel3)
        add_section_content(self.foldpanels, foldpanel3, panel3)

        # Plotting Parameters
        foldpanel3b = self.foldpanels.AddFoldPanel(caption="Additional Plotting Parameters", collapsed=True,
                                                   cbstyle=style3b)
        panel3b = wx.Panel(foldpanel3b, -1)

        gbox3b = wx.GridBagSizer(wx.VERTICAL)

        i = 0
        self.ctlpeakcm = wx.ComboBox(panel3b, wx.ID_ANY, style=wx.CB_READONLY)
        self.ctlpeakcm.Bind(wx.EVT_MOUSEWHEEL, self.on_mousewheel)
        self.ctlpeakcm.AppendItems(self.config.cmaps)
        self.controls.append(ColormapControls(((self.ctlpeakcm, "peakcmap", "cmaps"),)))

        gbox3b.Add(self.ctlpeakcm, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)
        gbox3b.Add(wx.StaticText(panel3b, label='Peaks Color Map: '), (i, 0), flag=wx.ALIGN_CENTER_VERTICAL)
        i += 1

        self.ctlpublicationmode = add_checkbox_control(self.controls, panel3b, "publicationmode", "Publication Mode", load_type=index)
        gbox3b.Add(self.ctlpublicationmode, (i, 1), flag=wx.ALIGN_CENTER_VERTICAL)

        self.replotbutton = wx.Button(panel3b, -1, "Replot")
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_replot, self.replotbutton)
        gbox3b.Add(self.replotbutton, (i, 0), span=(1, 1), flag=wx.EXPAND)
        self.replotbutton.SetToolTip(wx.ToolTip("Replot some of the plots. (Ctrl+N)"))

        panel3b.SetSizer(gbox3b)
        gbox3b.Fit(panel3b)
        add_section_content(self.foldpanels, foldpanel3b, panel3b)

        foldpanel4 = self.foldpanels.AddFoldPanel(caption="Sequence Matching", collapsed=False, cbstyle=style1c)
        panel4 = wx.Panel(foldpanel4, -1)
        sequence_sizer = wx.BoxSizer(wx.VERTICAL)
        sequence_sizer.Add(wx.StaticText(panel4, label="Sequence (ProForma):"), 0, wx.BOTTOM, 3)
        self.ctlsequence = wx.TextCtrl(panel4, style=wx.TE_MULTILINE, size=(235, 85))
        sequence_sizer.Add(self.ctlsequence, 0, wx.EXPAND | wx.BOTTOM, 6)
        settings = wx.FlexGridSizer(2, 2, 4, 5)
        settings.Add(wx.StaticText(panel4, label="Fragmentation:"), 0, wx.ALIGN_CENTER_VERTICAL)
        self.ctlfragmentation = wx.ComboBox(
            panel4, choices=["ETD", "ECD", "HCD", "CID", "EThcD", "SID", "IRMPD",
                             "BYCZ*", "UVPD", "UVPD4", "UVPD6", "UVPD9"], style=wx.CB_READONLY)
        self.ctlfragmentation.SetValue("ETD")
        settings.Add(self.ctlfragmentation, 0, wx.EXPAND)
        settings.Add(wx.StaticText(panel4, label="Tolerance (ppm):"), 0, wx.ALIGN_CENTER_VERTICAL)
        self.ctlfragmentppm = wx.TextCtrl(panel4, value="5", size=(65, -1))
        settings.Add(self.ctlfragmentppm)
        sequence_sizer.Add(settings, 0, wx.BOTTOM, 6)
        self.ctlmultiplemonoisotopics = wx.CheckBox(panel4, label="Match Multiple Monoisotopics")
        self.ctlmultiplemonoisotopics.SetValue(True)
        self.ctlsequence.SetToolTip(wx.ToolTip(
            "Sequence to match, in ProForma notation. Header lines starting with > are ignored."))
        self.ctlfragmentation.SetToolTip(wx.ToolTip("Fragmentation method, which sets the ion types to match"))
        self.ctlfragmentppm.SetToolTip(wx.ToolTip("Largest mass error allowed for a fragment match, in ppm"))
        self.ctlmultiplemonoisotopics.SetToolTip(wx.ToolTip(
            "Match all candidate monoisotopic masses of each peak.\nUncheck to match only its main monoisotopic mass."))
        sequence_sizer.Add(self.ctlmultiplemonoisotopics, 0, wx.BOTTOM, 6)
        self.matchsequencebutton = wx.Button(panel4, label="Match to Sequence")
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_match_sequence, self.matchsequencebutton)
        sequence_sizer.Add(self.matchsequencebutton, 0, wx.EXPAND)
        self.bruteforcebutton = wx.Button(panel4, label="Brute Force Match")
        self.parent.Bind(wx.EVT_BUTTON, self.pres.on_brute_force_match, self.bruteforcebutton)
        sequence_sizer.Add(self.bruteforcebutton, 0, wx.EXPAND | wx.TOP, 4)
        panel4.SetSizerAndFit(sequence_sizer)
        self.foldpanels.AddFoldPanelWindow(foldpanel4, panel4, fpb.FPB_ALIGN_WIDTH)

        bright = 250
        foldpanel1.SetBackgroundColour(wx.Colour(bright, bright, 255))
        foldpanel1b.SetBackgroundColour(wx.Colour(bright, bright, 255))
        foldpanel2.SetBackgroundColour(wx.Colour(255, 255, bright))
        foldpanel2b.SetBackgroundColour(wx.Colour(255, 255, bright))

        foldpanel3.SetBackgroundColour(wx.Colour(255, bright, bright))
        foldpanel3b.SetBackgroundColour(wx.Colour(255, bright, bright))
        foldpanel4.SetBackgroundColour(wx.Colour(bright, bright, 255))
        self.foldpanels.Thaw()

        sizercontrol.SetMinSize(wx.Size(250, 0))

        # Add to sizer and setup
        sizercontrolscrolled = wx.BoxSizer(wx.VERTICAL)
        sizercontrolscrolled.Add(self.foldpanels, 1, wx.EXPAND)
        self.scrolledpanel.SetSizer(sizercontrolscrolled)
        sizercontrolscrolled.Fit(self.scrolledpanel)

        # Add to top control sizer
        sizercontrol.Add(self.scrolledpanel, 1, wx.EXPAND)

        # Set top sizer
        self.SetSizer(sizercontrol)
        sizercontrol.Fit(self)


    def import_config_to_gui(self):
        """
        Imports parameters from the config object to the GUI.
        :return: None
        """

        tstart = time.perf_counter()
        self.Freeze()
        self.update_flag = False
        if self.config.batchflag == 0:
            for control in self.controls:
                control.load(self.config)
            for control in self.isodec_controls:
                control.load(self.config.idconfig)
            self.ctltypelist.SetValue(str(self.ctltypelist.GetValue()))

            if self.config.idconfig.phaseres == 4:
                self.ctlphaseres.SetSelection(0)
            else:
                self.ctlphaseres.SetSelection(1)

            self.ctlnegmode.SetValue(bool(self.config.idconfig.adductmass < 0))

        # If the batchflag is not 1, it will import the data range as well
        if self.config.batchflag != 1:
            self.ctlminmz.load(self.config)
            self.ctlmaxmz.load(self.config)

        self.Thaw()

    def export_gui_to_config(self, e=None):
        """
        Exports parameters from the GUI to the config object.
        :return: None
        """
        save_parameter_controls(
            (self.config, (*self.controls, self.ctlminmz, self.ctlmaxmz)),
            (self.config.idconfig, self.isodec_controls),
        )
        self.config.idconfig.analyte_type = self.ctltypelist.GetValue()
        if self.ctlphaseres.GetSelection() == 0:
            self.config.idconfig.phaseres = 4
        else:
            self.config.idconfig.phaseres = 8

        apply_adduct_polarity(self.config.idconfig, self.ctladductmass, self.ctlnegmode.GetValue())

    # .......................................................
    #
    #  The Main Panel
    #
    # .......................................................
    #
    # def on_backcheck(self, e):
    #     value = self.ctlbackcheck.Get3StateValue()
    #     if value == 1:
    #         self.ctlbuff.SetValue("100")
    #     elif value == 0:
    #         self.ctlbuff.SetValue("0")
    #     self.export_gui_to_config()

    def on_mousewheel(self, e):
        pass
