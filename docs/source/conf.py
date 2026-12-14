# Configuration file for the Sphinx documentation builder.
#
# This file only contains a selection of the most common options. For a full
# list see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Path setup --------------------------------------------------------------

# If extensions (or modules to document with autodoc) are in another directory,
# add these directories to sys.path here. If the directory is relative to the
# documentation root, use os.path.abspath to make it absolute, like shown here.
#
import os
import sys
from pathlib import Path
# sys.path.insert(0, os.path.abspath('.'))


# -- Project information -----------------------------------------------------

project = 'LBPM'
copyright = '2021'
author = 'James E McClure'

# The full version, including alpha/beta/rc tags
release = '1.0'


# -- General configuration ---------------------------------------------------

# Add any Sphinx extension module names here, as strings. They can be
# extensions coming with Sphinx (named 'sphinx.ext.*') or your custom
# ones.

extensions = [
    "breathe",
    'sphinx.ext.mathjax',
    'sphinx_rtd_size',
    'sphinxcontrib.bibtex'
]

math_number_all = True
math_eqref_format = "Eq. ({number})"
numfig = True
numfig_format = {
    'figure': 'Fig. %s -',
    'table': 'Table %s -',
}

bibtex_bibfiles = ['references.bib']
bibtex_encoding = 'utf-8'
bibtex_default_style = 'unsrt'

# Add any paths that contain templates here, relative to this directory.
templates_path = ['_templates']

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
# This pattern also affects html_static_path and html_extra_path.
exclude_patterns = [
    "_build",
    "**.ipynb_checkpoints",
    "**/.ipynb_checkpoints/*",
]

# -- Options for HTML output -------------------------------------------------

# The theme to use for HTML and HTML Help pages.  See the documentation for
# a list of builtin themes.
#
html_theme = 'alabaster'

# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory. They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
html_static_path = ['_static']

## Read the docs style:
if os.environ.get('READTHEDOCS') != 'True':
    html_theme = 'sphinx_rtd_theme'
    
#def setup(app):
#    app.add_stylesheet("fix_rtd.css")

sphinx_rtd_size_width = "100%"

html_css_files = [
    'css/eqno.css',
    'css/sidebar.css',
    'css/background-table-transparent.css',
    ]

html_js_files = ["css/sidebar.js"]

# -- Breathe configuration -------------------------------------------------

breathe_projects = {
    "LBPM Doxygen": str(
        Path(__file__).resolve().parents[2] / "build" / "doc" / "xml"
    )
}
breathe_default_project = "LBPM Doxygen"
breathe_default_members = ('members', 'undoc-members')
