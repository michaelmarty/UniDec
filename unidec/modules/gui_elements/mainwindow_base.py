"""Shared base for the main application windows."""

import wx
import wx.lib.scrolledpanel as scrolled
import platform, os
import numpy as np
import unidec.modules.miscwindows as miscwindows


class MainwindowBase(wx.Frame):
    """
    Main UniDec GUI Window.
    """

    def __init__(self, parent, title, config, iconfile=None, tabbed=None):
        """
        initialize window and feed in links to presenter and config.

        :param parent: GUniDec Presenter -> self.pres
        :param title: Window title (string)
        :param config: UniDecConfig object ->self.config
        :param iconfile: Path to the window icon. Default is None, which uses config.iconfile or logo.ico.
        :param tabbed: 1 to put the plots in tabs, 0 to show them together. Default is None, which decides from the display width.
        :return: None
        """
        wx.Frame.__init__(self, None, title=title)
        # Set presenter and config
        self.plotpanel = None
        self.peakpanel = None
        self.menu = None
        self.pres = parent
        self.config = config
        self.title = title
        self.controls = None
        self.plots = []
        self.plotnames = []
        self.meta = False
        self.resizeflag = False

        self.version = self.pres.eng.version

        if iconfile is None:
            if self.config.iconfile is not None and os.path.isfile(self.config.iconfile):
                iconfile = self.config.iconfile
                # print(self.config.iconfile)
            else:
                iconfile = "logo.ico"
                # print(self.config.iconfile)
        # Set Icon File
        try:
            if os.path.isfile(iconfile):
                favicon = wx.Icon(iconfile, wx.BITMAP_TYPE_ANY)
                wx.Frame.SetIcon(self, favicon)
                self.icon_path = os.path.abspath(iconfile)
            else:
                self.icon_path = None
        except Exception as e:
            print(e)
            self.icon_path = None

        # Get display size and intelligently reshape
        self.system = platform.system()
        self.displaysize = wx.GetDisplaySize()

        recentopenid = wx.NewIdRef()
        self.Bind(wx.EVT_MENU, self.pres.open_most_recent, id=recentopenid)

        self.defaultshortcuts = [["0", self.pres.open_most_recent, recentopenid]]


        # Bind to resize event
        # self.Bind(wx.EVT_SIZE, self.onResize)

        # Bind on Idle
        # self.Bind(wx.EVT_IDLE, self.onIdle)
        pass

    def _setup_spectrum_layout(self, tabbed, tabbed_below):
        self.tabbed = tabbed
        if tabbed is not None:
            return

        print("Display Size ", self.displaysize)
        width = self.displaysize[0]
        self.tabbed = int(width < tabbed_below)
        if not self.tabbed:
            for minimum, figsize, defaultwidth in (
                (3600, (12, 6), 2000),
                (2200, (9, 6), 1500),
                (1800, (6.5, 4.5), 1200),
                (1500, (5, 4), 1000),
                (1000, (4, 3), 800),
            ):
                if width >= minimum:
                    self.config.figsize = figsize
                    return defaultwidth
        return 800

    def _setup_status_bar(self, widths=(-1, -6, -4, -4, -5, -3, -3)):
        # wxWidgets 3.3 can report a false SB_GETRECT error during initialization.
        statusbar_log_silencer = wx.LogNull()
        self.CreateStatusBar(len(widths))
        self.SetStatusWidths(list(widths))
        del statusbar_log_silencer

    def _create_splitters(self, sash_position):
        style = wx.SP_3D | wx.SP_BORDER
        outer = wx.SplitterWindow(self, -1, style=style)
        inner = wx.SplitterWindow(outer, -1, style=style)
        peaks = wx.Panel(inner, -1)
        controls = scrolled.ScrolledPanel(inner, -1)
        inner.SplitVertically(peaks, controls, sashPosition=sash_position)
        return outer, inner, peaks, controls

    def _set_splitter_sash_behavior(self, outer, inner):
        outer.SetMinimumPaneSize(20)
        outer.SetSashGravity(0.99)
        inner.SetMinimumPaneSize(20)
        inner.SetSashGravity(0.5)

    def _layout_controls(self, panel, fit=True):
        sizer = wx.BoxSizer(wx.VERTICAL)
        sizer.Add(self.controls, 1, wx.EXPAND)
        panel.SetSizer(sizer)
        if fit:
            sizer.Fit(self)

    def _layout_splitter(self, splitter, fit=True):
        sizer = wx.BoxSizer(wx.HORIZONTAL)
        sizer.Add(splitter, 1, wx.EXPAND)
        self.SetSizer(sizer)
        if fit:
            sizer.Fit(self)

    def _layout_scrolling_plots(self, plotwindow, sizer):
        if self.system == "Linux":
            plotwindow.SetSizer(sizer)
            if self.plotpanel is None:
                sizer.Fit(self)
        else:
            plotwindow.SetSizerAndFit(sizer)
        plotwindow.SetupScrolling()
        plotwindow.SetFocus()
        plotwindow.Bind(wx.EVT_SET_FOCUS, self.onFocus)

    def _configure_plot_panel(self):
        self.plotpanel.SetMinSize(wx.Size(-1, -1))
        self.plotpanel.Bind(wx.EVT_SIZE, self.resize_plots)

    @staticmethod
    def plot_layout_menu_text(tabbed):
        if tabbed:
            return "Switch to Single Plot Window", "Put plots in single large window."
        return "Switch to Tabbed Plots Mode", "Put plots in individual tabs."

    def set_plot_layout(self, tabbed):
        """Replace the plot pane while keeping the rest of the window in place."""
        if tabbed == self.tabbed:
            return
        previous = self.plotpanel
        parent = previous.GetParent()
        self.tabbed = tabbed
        self.plotpanel = self._create_plot_panel(parent)
        if isinstance(parent, wx.SplitterWindow):
            parent.ReplaceWindow(previous, self.plotpanel)
        else:
            previous.GetContainingSizer().Replace(previous, self.plotpanel)
        previous.Hide()
        previous.Destroy()
        self._configure_plot_panel()

        label, help_text = self.plot_layout_menu_text(tabbed)
        self.menu.menufliptabbed.SetItemLabel(label)
        self.menu.menufliptabbed.SetHelp(help_text)
        parent.Layout()
        self.plotpanel.SetFocus()

    def onIdle(self, event):
        """
        On Idle, check if a resize has occured
        """
        if self.resizeflag:
            self.resizeflag = False
            self.resize()

    def onResize(self, event):
        """
        On resize, replot the data
        """
        # print("Resize")
        self.resizeflag = True

    def resize(self):
        pass

    def resize_plots(self, e=None):
        """
        Resize the plots to fit the window.
        :param e: Event
        :return: None
        """
        # print("Resizing Plots")
        newwidth = self.plotpanel.GetSize()[0]
        halfwidth = int(newwidth/2.)
        for child in self.plotpanel.GetChildren():
            child.SetMinSize(wx.Size(halfwidth, -1))
        # self.plotpanel.SetMinSize((newwidth, -1))
        self.plotpanel.Layout()
        # self.plotpanel.Refresh()

    def launch(self):
        self.Centre()
        self.Show(True)
        pass

    def setup_shortcuts(self, keys):
        """
        Setup shortcuts in GUI. Binds key combinations to functions in presenter (self.pres)
        :return: None
        """
        keys += self.defaultshortcuts
        ids = [k[2].GetId() for k in keys]
        tab = []
        for i, k in enumerate(keys):
            self.Bind(wx.EVT_MENU, k[1], id=ids[i])
            tab.append((wx.ACCEL_CTRL, ord(k[0]), ids[i]))
        self.SetAcceleratorTable(wx.AcceleratorTable(tab))
        pass

    def reset_zoom(self, e=None):
        """
        Reset zoom on all plots.
        :param e: wx Event
        :return: None
        """
        for plot in self.plots:
            plot.reset_zoom()

    def import_config_to_gui(self):
        self.controls.import_config_to_gui()

    def export_gui_to_config(self):
        self.controls.export_gui_to_config()

    def on_defaults(self, e):
        self.menu.on_defaults(e)

    def bind_peakpanel(self, meta=False):
        """
        Bind peakpanel events to presenter functions.

        :param meta: If True, binds the charge state event to on_charge_states_mud instead of on_charge_states
        :return: None
        """
        self.Bind(self.peakpanel.EVT_DELETE_SELECTION_2, self.pres.on_delete, self.peakpanel)
        if meta:
            self.Bind(self.peakpanel.EVT_CHARGE_STATE, self.pres.on_charge_states_mud, self.peakpanel)
        else:
            self.Bind(self.peakpanel.EVT_CHARGE_STATE, self.pres.on_charge_states, self.peakpanel)
        self.Bind(self.peakpanel.EVT_DIFFERENCES, self.pres.on_differences, self.peakpanel)
        self.Bind(self.peakpanel.EVT_MASSES, self.pres.on_label_masses, self.peakpanel)
        self.Bind(self.peakpanel.EVT_AREAS, self.pres.on_label_integral, self.peakpanel)
        self.Bind(self.peakpanel.EVT_NAMES, self.pres.on_label_names, self.peakpanel)
        self.Bind(self.peakpanel.EVT_COLOR_PEAKS, self.pres.on_color_peaks, self.peakpanel)

    def bind_plot_cursor(self):
        """Route motion from this window's plots to its status bar."""
        for plot in self.plots:
            plot.cursor_callback = self.on_motion

    def on_motion(self, xpos, ypos):
        """
        Report cursor coordinates from this window's plots in the status bar.
        :param xpos: x position fed from event
        :param ypos: y position fed from event
        :return: None
        """
        try:
            if xpos is not None and ypos is not None:
                self.SetStatusText("x=%.2f y=%.2f" % (xpos, ypos), number=6)
        except:
            pass

    def on_open_dir(self, e):
        save_dir = self.config.udir
        print("Opening directory:", save_dir)
        try:
            os.system(self.config.opencommand + "\"" + save_dir + "\"")
        except Exception as err:
            print("Error opening directory", err)

    def clear_all_plots(self, flag=0):
        """
        Clear every plot and reset the zoom.

        :param flag: Not used
        :return: None
        """
        for plot in self.plots:
            try:
                plot.clear_plot()
            except AttributeError:
                pass
        self.reset_zoom()

    def clear_plots(self, flag=0):
        self.clear_all_plots(flag)
        try:
            self.peakpanel.clear_list()
        except:
            pass

    # .......................................................
    #
    #  Saving Figures
    #
    # .......................................................

    def save_all_figures(self, extension, extension2='', e=0, header=None, **kwargs):
        """
        Save All of the Figures. Will name as header+extension2+_FigureX.+exetension
        :param extension: Figure type (pdf, eps, png). Anything accepted by matplotlib
        :param extension2: Additional text to include in the figure header.
        :param e: Dummy wx Event
        :param header: Option to add different header. Default of none yields self.outfname as the path header
        :param kwargs: Any keywards to pass to the matplotlib savefig command such as Transparent or DPI
        :return: figureflags, files (the figures that were successfully saved and the files that they were saved to)
        """
        self.SetStatusText("Saving Figures", number=5)
        figureflags = []
        files = []
        for i, plot in enumerate(self.plots):
            if header is None:
                stem = (extension2.strip("_") + "_" if extension2.strip("_") else "") + self.plotnames[i]
                name1 = self.config.output_file(stem + "." + extension)
            else:
                name1 = header + extension2 + "_" + self.plotnames[i] + "." + extension
            if plot.flag:
                plot.on_save_fig(e, name1, **kwargs)
                figureflags.append(i + 1)
                files.append([i + 1, name1])
        return figureflags, files

    def on_save_figure_eps(self, e):
        """
        Save all figures as EPS
        :param e: Dummy wx event
        :return: lists of the saved figure numbers and file names
        """
        self.SetStatusText("Saving", number=5)
        figureflags, files = self.save_all_figures("eps")
        self.SetStatusText("Saved to .eps", number=5)
        return figureflags, files

    def on_save_figure_png(self, e, **kwargs):
        """
        Save all figures as PNG
        :param e: Dummy wx event
        :param kwargs: keywards to pass to matplotlib savefig
        :return: None
        """
        self.SetStatusText("Saving", number=5)
        flags, self.pngs = self.save_all_figures("png", **kwargs)
        self.SetStatusText("Saved to .png", number=5)
        pass

    def on_save_figure_pdf(self, e):
        """
        Saves all figures as PDF
        :param e: Dummy wx event
        :return: lists of the saved figure numbers and file names
        """
        self.SetStatusText("Saving", number=5)
        figureflags, files = self.save_all_figures("pdf")
        self.SetStatusText("Saved to .pdf", number=5)
        return figureflags, files

    def on_save_figure_dialog(self, e):
        """
        Open dialog box to set the parameters for figure type, size, and path to save.
        :param e: Dummy wx event
        :return: lists of the saved figure numbers and file names
        """
        figsize = self.plots[0].GetSize()
        dpi = wx.ScreenDC().GetPPI()
        defaultsize = np.array([figsize[0] / dpi[0], figsize[1] / dpi[1]])
        defaultrect = np.array([0.11, 0.11, 0.8, 0.8])
        figureflags = []
        files = []

        dlg = miscwindows.SaveFigureDialog(self)
        dlg.initialize_interface(self.config)
        code = dlg.ShowModal()

        if code == wx.ID_OK:
            directory = dlg.directory
            header = dlg.header
            extension = dlg.extension
            transparent = dlg.transparent
            dpi = dlg.dpi
            try:
                dpi = int(dpi)
            except Exception as e:
                print(e, dpi)
                dpi = None

            path = os.path.join(directory, header)
            self.figsize = np.array(dlg.figsize)
            self.rect = np.array(dlg.rect)

            if not np.all(defaultsize == self.figsize) or not np.all(defaultrect == self.rect):
                plots = self.shrink_all_figures()
                self.SetStatusText("Saving Figures", number=5)
                figureflags, files = self.save_all_figures(extension, extension2="", header=path,
                                                           transparent=transparent, dpi=dpi)
                for plot in plots:
                    plot.resize = 1
                    plot.size_handler()
            else:
                figureflags, files = self.save_all_figures(extension, extension2="", header=path,
                                                           transparent=transparent, dpi=dpi)
            # print self.directory
            self.SetStatusText("Saved Figures", number=5)
            # TODO: Remember Values from previous
        return figureflags, files

    def shrink_figure(self, plot, figsize=None, rect=None):
        """
        Resize a plot to a set figure size.

        :param plot: Plot object to shrink
        :param figsize: Width and height in inches. Default is self.figsize.
        :param rect: Position of the axes as fractions [left, bottom, width, height]. Default is self.rect.
        :return: None
        """
        if figsize is None:
            figsize = self.figsize
        if rect is None:
            try:
                rect = self.rect
            except:
                rect = [0.11, 0.11, 0.8, 0.8]
                self.rect = rect
        r02 = rect[0] + rect[2]
        cbarpad = 0.02
        if plot.flag:
            dpi = wx.ScreenDC().GetPPI()
            figsize2 = (int(figsize[0] * dpi[0]), int(figsize[1] * dpi[1]))
            plot.resize = 0
            plot.canvas.SetSize(figsize2)
            plot.canvas.draw()
            # plot.set_nticks(5)
            plot.subplot1.set_position(rect)
            if plot.cbar is not None:
                plot.cbar.ax.set_position([r02 + cbarpad, rect[1], 1 - r02 - cbarpad, rect[3]])
            plot.repaint()

    def shrink_all_figures(self, figsize=None, rect=None):
        """
        Resize all plots to a set figure size.

        :param figsize: Width and height in inches. Default is self.figsize.
        :param rect: Position of the axes as fractions [left, bottom, width, height]. Default is self.rect.
        :return: List of the plot objects
        """
        if figsize is None:
            figsize = self.figsize
        for plot in self.plots:
            self.shrink_figure(plot, figsize=figsize, rect=rect)
        return self.plots

    def on_save_figure_small(self, e):
        """
        Preset to shrink figures to 4.5 in by 3 in and save as PDF.
        :param e: Dummy wx event
        :return: None
        """
        self.figsize = (4.5, 3.0)
        self.rect = [0.2, 0.2, 0.6, 0.7]
        plots = self.shrink_all_figures()
        self.SetStatusText("Saving Figures", number=5)
        figureflags, files = self.save_all_figures("pdf", extension2="_Thumb")
        self.SetStatusText("Saved to Thumbnails", number=5)
        for plot in plots:
            plot.resize = 1
            plot.size_handler()
        pass

    def onFocus(self, event):
        self.plotpanel.SetFocus()

    def on_about(self, e):
        dlg = wx.MessageDialog(self,
                               "UniDec GUI version " + self.version +
                               "\nPlease contact mtmarty@utexas.edu with any questions, bugs, or features to add.\n"
                               "The latest version may be found at https://github.com/michaelmarty/UniDec/releases.\n"
                               "RawFileReader reading tool. Copyright © 2016 by Thermo Fisher Scientific, Inc. All rights reserved.\n"
                               "If used in publication, please cite Marty et Al. Anal. Chem. 2015, DOI: 10.1021/acs.analchem.5b00140 ",
                               "About UniDec", wx.OK | wx.CENTER)
        dlg.ShowModal()
        dlg.Destroy()

    def on_exit(self, e=None):
        self.Close(True)
