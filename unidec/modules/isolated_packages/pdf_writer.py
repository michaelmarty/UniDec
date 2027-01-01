"""Write UniDec reports with Matplotlib's PDF backend."""

from contextlib import contextmanager, nullcontext
from datetime import datetime, timezone
from io import BytesIO
from itertools import zip_longest
from pathlib import Path
from tempfile import NamedTemporaryFile
from textwrap import wrap

from matplotlib import rc_context
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import to_rgb
from matplotlib.figure import Figure
from matplotlib.image import imread
from matplotlib.lines import Line2D
from matplotlib.text import Text

from unidec.modules.peakstructure import spectrum_peak_points


def _lines(value, width):
    return wrap(str(value), width=width) or [""]


def _write_table(pdf, title, headers, rows, widths, summary=None, plot_image=None):
    start = 0
    row_height = 0.020
    while start < len(rows):
        page = Figure(figsize=(8.5, 11), facecolor="white")
        top = 0.93
        if start == 0 and summary:
            page.text(0.075, top, "UniDec Report", fontsize=22, weight="bold")
            page.text(0.075, top - 0.025, summary, va="top", fontsize=9,
                      family="DejaVu Sans Mono", parse_math=False)
            top -= 0.065 + 0.015 * len(summary.splitlines())
        if start == 0 and plot_image is not None:
            image_height, image_width = plot_image.shape[:2]
            plot_height = min(0.39, 0.85 * 8.5 / 11 * image_height / image_width)
            plot_axes = page.add_axes([0.075, top - plot_height, 0.85, plot_height])
            plot_axes.imshow(plot_image, interpolation="none")
            plot_axes.set_axis_off()
            top -= plot_height + 0.035
        page.text(0.075, top, title, fontsize=15, weight="bold")
        table_height = top - 0.08
        ax = page.add_axes([0.075, 0.06, 0.85, table_height])
        ax.set_axis_off()
        rows_per_page = min(30, max(1, int(table_height / row_height) - 1))
        cells, colors = zip(*rows[start:start + rows_per_page])
        height = row_height * (len(cells) + 1) / table_height
        table = ax.table(cellText=cells, colLabels=headers, colWidths=widths,
                         cellColours=[[color] * len(headers) for color in colors],
                         cellLoc="left", colLoc="left", bbox=[0, 1 - height, 1, height])
        table.auto_set_font_size(False)
        table.set_fontsize(8)
        for (row, _), cell in table.get_celld().items():
            cell.PAD = 0.05
            cell.set_edgecolor("#dce2ea")
            cell.get_text().set_parse_math(False)
            cell.get_text().set_fontfamily("DejaVu Sans Mono")
            if row == 0:
                cell.set_facecolor("#24364b")
                cell.get_text().set(color="white", weight="bold")
        pdf.savefig(page)
        start += len(cells)


@contextmanager
def _without_tex(figure):
    # Honor the plot's appearance while keeping export independent of LaTeX.
    tex_labels = [label for label in figure.findobj(Text) if label.get_usetex()]
    try:
        for label in tex_labels:
            label.set_usetex(False)
        yield
    finally:
        for label in tex_labels:
            label.set_usetex(True)


@contextmanager
def _spectrum_markers(axes, peaks, threshold):
    """Overlay assignment markers for export without changing the plot limits."""
    markers = []
    try:
        for peak in peaks:
            if peak.ignore:
                continue
            points = spectrum_peak_points(peak, threshold)
            if points is None or len(points) == 0:
                continue
            marker = Line2D(points[:, 0], points[:, 1], linestyle="none", marker=peak.marker,
                            color=peak.color, markeredgecolor="black", markersize=5,
                            markeredgewidth=0.5, zorder=5)
            markers.append(axes.add_artist(marker))
        yield
    finally:
        for marker in markers:
            marker.remove()


def write_pdf_report(filename, config, peaks, figures, *, mass_figure=None, spectrum_axes=None):
    """Write the run summary, peaks, existing plot figures, and active parameters."""
    filename = Path(filename)
    peaks = tuple(peaks)
    source = "\n".join(_lines(config.filename, 90))
    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")
    summary = f"File: {source}\nTime: {timestamp}\nError: {config.error}"

    peak_rows = []
    for peak in peaks:
        color = tuple(0.76 + 0.24 * channel for channel in to_rgb(peak.color))
        label, *continuation = _lines(peak.label, 44)
        peak_rows.append(((peak.textmarker, f"{peak.mass:.10g}", f"{peak.height:.10g}", label), color))
        peak_rows.extend((("", "", "", line), color) for line in continuation)
    if not peak_rows:
        peak_rows.append((("", "", "", "No peaks available"), "white"))

    parameter_rows = []
    for index, (key, value) in enumerate(config.report_dict().items()):
        color = "#f3f6fa" if index % 2 else "white"
        lines = zip_longest(_lines(key, 32), _lines(value, 57), fillvalue="")
        parameter_rows.extend((row, color) for row in lines)

    # Replace the destination only after PdfPages has finalized the report.
    temp_path = None
    try:
        with NamedTemporaryFile(dir=filename.parent, suffix=".pdf", delete=False) as stream:
            temp_path = Path(stream.name)
            with rc_context({"text.usetex": False, "pdf.use14corefonts": False,
                             "pdf.fonttype": 42, "savefig.bbox": None}), PdfPages(
                stream, metadata={"Title": "UniDec Report", "Creator": "UniDec"}
            ) as pdf:
                mass_image = None
                if mass_figure is not None:
                    # Capture the live plot without resizing or reparenting its axes.
                    with BytesIO() as image, _without_tex(mass_figure):
                        mass_figure.savefig(image, format="png", dpi=300, facecolor="auto", edgecolor="auto")
                        image.seek(0)
                        mass_image = imread(image, format="png")
                _write_table(pdf, "Peak Information", ("Symbol", "Mass (Da)", "Intensity", "Name"),
                             peak_rows, (0.10, 0.21, 0.20, 0.49), summary, mass_image)
                for figure in figures:
                    markers = nullcontext()
                    if spectrum_axes is not None and spectrum_axes.figure is figure:
                        markers = _spectrum_markers(spectrum_axes, peaks, config.peakplotthresh)
                    with _without_tex(figure), markers:
                        pdf.savefig(figure, facecolor="auto", edgecolor="auto")
                _write_table(pdf, "Parameters", ("Parameter", "Value"), parameter_rows, (0.36, 0.64))
        temp_path.replace(filename)
    finally:
        if temp_path is not None:
            temp_path.unlink(missing_ok=True)
