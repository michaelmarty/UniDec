"""Common styling and spacing for the main control sections."""

import wx
from wx.lib.agw import foldpanelbar as fpb


def caption_style(first=None, second=(255, 255, 255)):
    style = fpb.CaptionBarStyle()
    if first is not None:
        style.SetFirstColour(wx.Colour(*first))
    style.SetSecondColour(wx.Colour(*second))
    return style


def add_section_content(bar, section, panel):
    bar.AddFoldPanelWindow(section, panel, fpb.FPB_ALIGN_WIDTH)
    bar.AddFoldPanelWindow(section, wx.StaticText(section, -1, " "), fpb.FPB_ALIGN_WIDTH)
