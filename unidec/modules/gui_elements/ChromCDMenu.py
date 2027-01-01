"""Menu bar for the UniChromCD window."""

from unidec.modules.gui_elements import CDMenu


class CDMenu(CDMenu.CDMenu):
    """UniChromCD menu additions layered on top of the UniDecCD menu."""

    chrom_mode = True
