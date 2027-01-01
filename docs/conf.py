# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

import re
import sys
from datetime import date
from pathlib import Path

try:
    import tomllib
except ModuleNotFoundError:  # Python 3.10
    import tomli as tomllib

# Make the public repository importable on Windows and in the Linux Pages runner.
repository_root = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(repository_root))
from unidec._version import __version__

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

with (repository_root / 'pyproject.toml').open('rb') as pyproject_file:
    project_metadata = tomllib.load(pyproject_file)['project']

project = project_metadata['name']
copyright = (f'2016-{date.today().year}, University of Oxford, Arizona Board of Regents on behalf of the '
             'University of Arizona, and The University of Texas at Austin')
author = 'Michael Marty'

release = __version__
version = release

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration
# Run docs/generate.bat on Windows to regenerate the API pages and build HTML.

extensions = ['sphinx.ext.autodoc', 'sphinx.ext.napoleon', 'myst_parser']

# Avoid importing optional GUI, training, vendor, and platform-specific
# dependencies on the documentation runner.
autodoc_mock_imports = [
    'Scripts',
    'System',
    'ThermoFisher',
    'clr',
    'isodec',
    'isogen',
    'isogen_tools',
    'isogenatom',
    'isogenatom_trainingdata',
    'isogenpep_trainingdata',
    'massql',
    'matchms',
    'molmass',
    'sqlalchemy',
    'torch',
    'torchvision',
    'unidec.IsoDec.IsoGen.isogenc',
    'unidec.IsoDec.isogenwrapper',
    'unidec.modules.unidecwrapper',
    'wx',
]

source_suffix = {
    '.rst': 'restructuredtext',
    '.txt': 'markdown',
    '.md': 'markdown',
}

exclude_patterns = ['_build']
myst_heading_anchors = 3

# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = 'furo'
html_baseurl = 'https://michaelmarty.github.io/UniDec/'


def separate_field_list(app, what, name, obj, options, lines):
    """Add the blank line that reST needs between a description and its first field, such as :param."""
    for i, line in enumerate(lines):
        if re.match(r':(param|type|returns?|rtype|raises?)\b', line):
            if i > 0 and lines[i - 1].strip():
                lines.insert(i, '')
            return


def setup(app):
    app.connect('autodoc-process-docstring', separate_field_list)
