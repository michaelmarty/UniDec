"""Settings panel for the UniChromCD window."""

from unidec.modules.gui_elements import CD_controls


class main_controls(CD_controls.main_controls):
    """UniChromCD controls layered on top of the shared UniDecCD controls."""

    chrom_mode = True
