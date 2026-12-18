"""Generate Sphinx API pages while excluding import-unsafe scripts."""

import argparse
from collections import defaultdict
import csv
from io import StringIO
from pathlib import Path
import sys

REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
SOURCE_DIRECTORY = REPOSITORY_ROOT / "docs" / "api" / "generated"
PACKAGE_DIRECTORY = REPOSITORY_ROOT / "unidec"

# These are executable training, test, data-generation, or native-library
# wrappers rather than import-safe public API modules.
EXCLUDE_PATTERNS = [
    PACKAGE_DIRECTORY / "__main__.py",
    PACKAGE_DIRECTORY / "gui_self_test.py",
    PACKAGE_DIRECTORY / "IsoDec" / "*.so",
    PACKAGE_DIRECTORY / "IsoDec" / "train.py",
    PACKAGE_DIRECTORY / "IsoDec" / "isogenwrapper.py",
    PACKAGE_DIRECTORY / "IsoDec" / "IsoGen" / "isogenc.py",
    PACKAGE_DIRECTORY / "IsoDec" / "IsoGen" / "*training*.py",
    PACKAGE_DIRECTORY / "metaunidec" / "test_MUD.py",
    PACKAGE_DIRECTORY / "modules" / "unidecwrapper.py",
]

WORKFLOW_NOTES = {
    "cdzsig": "Nonzero values require ``CDzbins=1``. See the :doc:`CD-MS guide </guides/cd-ms>`.",
    "chromsig": "See the :doc:`UniChrom guide </guides/unichrom>` for coupled deconvolution in UniChrom.",
    "HTtimepad": "See the :ref:`unichromcd-parameter-session` for an example.",
    "time_start": "Set both ``time_start`` and ``time_end`` with start below end, or clear both. "
                  "See the :doc:`UniChrom guide </guides/unichrom>` for windowing behavior.",
}


def parse_args() -> argparse.Namespace:
    """Parse command-line options."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=SOURCE_DIRECTORY)
    return parser.parse_args()


def render_parameter_reference() -> str:
    """Render the supported engines' public schemas and initial values."""
    from unidec.engine import UniDec
    from unidec.metaunidec.mudeng import MetaUniDec
    from unidec.modules.CDEng import UniDecCD
    from unidec.modules.ChromEng import ChromEngine
    from unidec.modules.HTEng import UniChromCDEng
    from unidec.modules.IMEng import UniDecIM

    engines = (
        ("ms", UniDec), ("imms", UniDecIM), ("cdms", UniDecCD),
        ("metaunidec", MetaUniDec), ("unichrom", ChromEngine), ("uccd", UniChromCDEng),
    )
    schemas = {}
    modes = defaultdict(list)
    defaults = defaultdict(lambda: defaultdict(list))
    for mode, engine in engines:
        config = engine().config
        values = config.parameter_values()
        for name, spec in config.parameter_schema().items():
            schemas.setdefault(name, spec)
            modes[name].append(mode)
            defaults[name][repr(values[name])].append(mode)

    rows = StringIO()
    writer = csv.writer(rows, lineterminator="\n", quoting=csv.QUOTE_ALL)
    for name in sorted(schemas, key=str.casefold):
        spec = schemas[name]
        bounds = []
        if spec["minimum"] is not None:
            bounds.append(f"≥ {spec['minimum']:g}")
        if spec["maximum"] is not None:
            bounds.append(f"≤ {spec['maximum']:g}")
        if spec["choices"] is not None:
            bounds.append("One of " + ", ".join(map(str, spec["choices"])))
        groups = defaults[name]
        if len(groups) == 1:
            default = f"``{next(iter(groups))}``"
        else:
            default = "; ".join(f"``{value}`` ({', '.join(group)})" for value, group in groups.items())
        description = " ".join(filter(None, (spec["description"], WORKFLOW_NOTES.get(name))))
        writer.writerow([
            f"``{name}``", spec["dtype"], description, spec["units"] or "—",
            "; ".join(bounds) or "—", ", ".join(modes[name]), default,
            "Yes" if spec["optional"] else "No", spec["affects"],
        ])

    title = "Public parameter reference"
    page = [
        ".. Generated from the public configuration API by generate_api_docs.py.",
        "",
        title,
        "=" * len(title),
        "",
        "Mode names match the :doc:`supported workflows </api/modes>`.",
        "Defaults are the public values on a fresh engine before opening data or loading settings.",
        "A default listed without mode names applies to every mode in that row.",
        "Bounds are inclusive. Optional parameters accept ``None`` to clear a value.",
        "The Stage column identifies the associated operation. Sessions can invalidate",
        "additional results after an update.",
        "",
        ".. csv-table::",
        '   :header: "Name", "Type", "Description", "Units", "Bounds or choices", "Modes", "Default", "Optional", "Stage"',
        "",
        *(f"   {row}" for row in rows.getvalue().splitlines()),
        "",
    ]
    return "\n".join(page)


if __name__ == "__main__":
    from sphinx.ext.apidoc import main as apidoc_main

    arguments = parse_args()
    output_directory = arguments.output_dir.resolve()
    output_directory.mkdir(parents=True, exist_ok=True)
    apidoc_main(
        [
            "--force",
            "--remove-old",
            "--module-first",
            "--output-dir",
            str(output_directory),
            str(PACKAGE_DIRECTORY),
            *(str(pattern) for pattern in EXCLUDE_PATTERNS),
        ]
    )
    sys.path.insert(0, str(REPOSITORY_ROOT))
    (output_directory / "parameters.rst").write_text(render_parameter_reference(), encoding="utf-8", newline="\n")
