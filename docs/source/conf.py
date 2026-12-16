# Configuration file for the Sphinx documentation builder.

import sys
from pathlib import Path

sys.path.insert(0, Path(__file__).parents[2].resolve().as_posix())

project = "pySSE"
copyright = "University of Manchester 2026"
author = "S. Boogert, S. Wen"

extensions = [
    "sphinx.ext.githubpages",
    "autoapi.extension",
    "sphinx.ext.napoleon",
    "sphinx.ext.mathjax",
    "sphinx.ext.intersphinx",
    "sphinx.ext.inheritance_diagram",
    "sphinx_copybutton",
    "sphinx_inline_tabs",
]

source_suffix = {
    ".rst": "restructuredtext",
}
master_doc = "index"
language = "python"

# Furo theme
html_theme = "furo"
html_theme_options = {
    "source_repository": "https://github.com/stewartboogert/pySSE",
    "source_branch": "main",
    "source_directory": "docs/source",
}
html_title = f"{project}"

autodoc_default_options = {"ignore-module-all": True}

# Render NumPy-style "Attributes" sections as inline :ivar: fields rather than
# separate .. attribute:: directives, so they don't duplicate the attributes
# that autoapi already documents.
napoleon_use_ivar = True

# intersphinx
intersphinx_mapping = {
    "python": ("https://docs.python.org/3", None),
    "numpy": ("http://docs.scipy.org/doc/numpy", None),
    "scipy": ("http://docs.scipy.org/doc/scipy/reference", None),
    "pandas": ("https://pandas.pydata.org/docs", None),
    "matplotlib": ("http://matplotlib.org/stable", None),
}  # add new intersphinx mappings here

# sphinx-autoapi
autoapi_dirs = ["../../src/pySSE"]
autodoc_typehints = "description"
autoapi_ignore = ["*.ipynb_checkpoints*"]
# Do not re-document names imported into a package __init__ (they are already
# documented in the submodule that defines them). Avoids "duplicate object
# description" warnings.
autoapi_options = ["members",
                   "undoc-members",
                   "show-inheritance",
                   "show-module-summary",
                   "imported-members"]

import logging as _logging

class _DropDuplicateYaml2acccoords(_logging.Filter):
    """Drop the one un-suppressible duplicate-object warning for yaml2acccoords.

    yaml2acccoords is imported into two submodules and re-exported via
    ``from ._x import *``, so autoapi documents it twice. Sphinx logs this
    with no warning type, so suppress_warnings can't target it — we drop just
    that single log record and leave every other warning (and -W) intact.
    """
    def filter(self, record):
        msg = record.getMessage()
        return not ("duplicate object description" in msg and "yaml2acccoords" in msg)


def setup(app):
    filt = _DropDuplicateYaml2acccoords()
    for _name in ("sphinx", "sphinx.domains.python"):
        _logger = _logging.getLogger(_name)
        _logger.addFilter(filt)
        for _handler in _logger.handlers:
            _handler.addFilter(filt)