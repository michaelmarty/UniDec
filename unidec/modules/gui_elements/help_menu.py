"""Help menu shared by the UniDec applications."""

import webbrowser

import wx

DOCUMENTATION_URL = "https://michaelmarty.github.io/UniDec/user/index.html"


def open_documentation(event=None):
    """Open the online documentation in the default web browser."""
    webbrowser.open(DOCUMENTATION_URL)


def add_documentation_item(window, help_menu):
    """Add a Documentation item to help_menu and bind it on window."""
    item = help_menu.Append(wx.ID_ANY, "Documentation", "Open the UniDec documentation in a web browser")
    window.Bind(wx.EVT_MENU, open_documentation, item)
    return item


def append_help_menu(window, menu_bar):
    """Append a Help menu with a Documentation item to menu_bar."""
    help_menu = wx.Menu()
    add_documentation_item(window, help_menu)
    menu_bar.Append(help_menu, "&Help")
    return help_menu
