# Configuration file for the Sphinx documentation builder.
#
# This file only contains a selection of the most common options. For a full
# list see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Path setup --------------------------------------------

# If extensions (or modules to document with autodoc) are in another directory,
# add these directories to sys.path here. If the directory is relative to the
# documentation root, use os.path.abspath to make it absolute, like shown here.
#
# import os
# import sys
# sys.path.insert(0, os.path.abspath('.'))


# -- Project information -----------------------------------
import os
import sys
import hashlib
from pathlib import Path

try:
    import tomllib
except ModuleNotFoundError:  # Python 3.10
    import tomli as tomllib

sys.path.insert(0, os.path.abspath('.'))
sys.path.insert(0, os.path.abspath("../ler")) 

# Import version dynamically
def get_version():
    version_file = os.path.join(os.path.dirname(__file__), "..", "ler", "_version.py")
    version_dict = {}
    with open(version_file) as f:
        exec(f.read(), version_dict)
    return version_dict['__version__']

project = 'ler'
copyright = '2023, Phurailatpam Hemantakumar'
author = 'Phurailatpam Hemantakumar'
release = get_version()
with (Path(__file__).resolve().parents[1] / "pyproject.toml").open("rb") as metadata:
    python_requirement = tomllib.load(metadata)["project"]["requires-python"]
rst_epilog = f".. |python-requirement| replace:: {python_requirement}"


# -- General configuration ---------------------------------

# Add any Sphinx extension module names here, as strings. They can be
# extensions coming with Sphinx (named 'sphinx.ext.*') or your custom
# ones.
extensions = [
    "nbsphinx",
    "sphinx.ext.mathjax",
    "numpydoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.autosectionlabel",
    "sphinx.ext.inheritance_diagram",
    "sphinx_design",
    "sphinx.ext.viewcode",
    "sphinx.ext.intersphinx",
    "sphinx.ext.napoleon",
    "sphinx_copybutton",
    "autoapi.extension",
    "sphinxcontrib.mermaid",
    "myst_parser",
    "sphinx_rtd_dark_mode",
    "sphinx.ext.githubpages",
]

# MathJax configuration for proper math rendering
mathjax3_config = {
    "tex": {
        "inlineMath": [["$", "$"], ["\\(", "\\)"]],
        "displayMath": [["$$", "$$"], ["\\[", "\\]"]],
        "processEscapes": True,
        "processEnvironments": True,
    },
    "options": {
        "ignoreHtmlClass": "tex2jax_ignore",
        "processHtmlClass": "tex2jax_process",
    },
}

# Add any paths that contain templates here, relative to this directory.
templates_path = ['_templates']
template_bridge = 'software_names.SoftwareNameTemplates'
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store', '.ipynb_checkpoints','.ipynb', "venv", ".*", '**.ipynb_checkpoints', '**/*.ipynb_checkpoints', '**/**/*.ipynb_checkpoints', '**/**/**/*.ipynb_checkpoints']
autodoc_member_order = 'bysource'
numpydoc_show_class_members = False
autosectionlabel_prefix_document = True

# -- Napoleon options
napoleon_include_special_with_doc = True
pygments_style = 'sphinx'

# Don't mess with double-dash used in CLI options
smartquotes_action = "qe"

# -- MyST Parser Configuration -----------------------------------
# myst_fence_as_directive = ["mermaid"]
myst_enable_extensions = [
    "amsmath",
    "colon_fence",
    "deflist",
    "dollarmath",
    "fieldlist",
    "html_admonition",
    "html_image",
    "replacements",
    "smartquotes",
    "strikethrough",
    "substitution",
    "tasklist",
]

# Configure math rendering for MyST
myst_dmath_double_inline = True
myst_dmath_allow_labels = True
myst_dmath_allow_space = True
myst_dmath_allow_digits = True
myst_update_mathjax = False

# -- Options for HTML output -------------------------------

# The theme to use for HTML and HTML Help pages.  See the documentation for
# a list of builtin themes.
#
html_theme = 'sphinx_rtd_theme'

# -- Dark mode configuration for sphinx_rtd_dark_mode -----------------
# Enable dark mode toggle
default_dark_mode = False  # Set to True to default to dark mode

# HTML theme options for better dark mode support
html_theme_options = {
    'logo_only': False,
    'display_version': True,
    'prev_next_buttons_location': 'bottom',
    'style_external_links': False,
    'vcs_pageview_mode': '',
    'style_nav_header_background': '#2980b9',  # RTD theme blue background
    # Sidebar navigation
    'collapse_navigation': True,
    'sticky_navigation': True,
    'navigation_depth': 4,
    'includehidden': True,
    'titles_only': False
}

# -- Plausible support
ENABLE_PLAUSIBLE = os.environ.get("READTHEDOCS_VERSION_TYPE", "") in ["branch", "tag"]
html_context = {
    "enable_plausible": ENABLE_PLAUSIBLE,
    "ler_refinements_version": hashlib.sha256(
        (Path(__file__).parent / "_static" / "ler-refinements.css").read_bytes()
    ).hexdigest()[:12],
}

# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory. They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
html_static_path = ['_static']
# Add this line to ensure the .nojekyll file is copied
html_extra_path = ['_static/.nojekyll']

html_css_files = [
    'scalefix.css',
    'custom.css',  # Add this line to include your custom CSS
]

# Ensure PDF files are copied to the build
html_copy_source = True

# -- Configure autoapi -------------------------------------
autodoc_typehints = "signature"  # autoapi respects this

autoapi_type = "python"
autoapi_dirs = ["../ler"]
autoapi_root = "autoapi"             # default output subdir used by toctree refs
autoapi_template_dir = "_templates/autoapi"
autoapi_options = [
    "members", "undoc-members", "show-module-summary",
    "show-inheritance", "special-members", "imported-members",
]
autoapi_add_toctree_entry = True
# autoapi_python_use_implicit_namespaces = True
autoapi_keep_files = False
# autoapi_generate_api_docs = False

# -- Napoleon options
napoleon_include_special_with_doc = True

def skip_member(app, what, name, obj, skip, options):
    if what == "ler.ler.C":
        skip = True
        
    if "ler.ler" in name:
        if obj.name in [
            "C",
        ]:
            skip = True
    return skip

from docutils import nodes
from docutils.parsers.rst import roles

# orange role
def orange_role(role, rawtext, text, lineno, inliner, options={}, content=[]):
    node = nodes.inline(rawtext, text, classes=["orange"])
    return [node], []

def orange_first_letter(role, rawtext, text, lineno, inliner, options={}, content=[]):
    # Create two nodes: one for the first letter with a class and one for the rest
    first_letter = nodes.inline(rawtext, text[0], classes=["orange"])
    rest = nodes.inline(rawtext, text[1:], classes=[])
    return [first_letter, rest], []

# for red
def red_role(role, rawtext, text, lineno, inliner, options={}, content=[]):
    node = nodes.inline(rawtext, text, classes=["red"])
    return [node], []

def red_first_letter(role, rawtext, text, lineno, inliner, options={}, content=[]):
    # Create two nodes: one for the first letter with a class and one for the rest
    first_letter = nodes.inline(rawtext, text[0], classes=["red"])
    rest = nodes.inline(rawtext, text[1:], classes=[])
    return [first_letter, rest], []

# for yellow
def yellow_role(role, rawtext, text, lineno, inliner, options={}, content=[]):
    node = nodes.inline(rawtext, text, classes=["yellow"])
    return [node], []

def yellow_first_letter(role, rawtext, text, lineno, inliner, options={}, content=[]):
    # Create two nodes: one for the first letter with a class and one for the rest
    first_letter = nodes.inline(rawtext, text[0], classes=["yellow"])
    rest = nodes.inline(rawtext, text[1:], classes=[])
    return [first_letter, rest], []

# for blue
def blue_role(role, rawtext, text, lineno, inliner, options={}, content=[]):
    node = nodes.inline(rawtext, text, classes=["blue"])
    return [node], []
def blue_first(role, rawtext, text, lineno, inliner, options={}, content=[]):
    # Create two nodes: one for the first letter with a class and one for the rest
    first_letter = nodes.inline(rawtext, text[0], classes=["blue"])
    rest = nodes.inline(rawtext, text[1:], classes=[])
    return [first_letter, rest], []



def setup(app):
    from software_names import plain_package_headings, link_notebook_contents
    app.connect("doctree-read", plain_package_headings)
    app.connect("doctree-resolved", link_notebook_contents)
    # Register autoapi skip member callback
    app.connect("autoapi-skip-member", skip_member)
    # Register custom roles
    roles.register_local_role('orange', orange_role)
    roles.register_local_role('orange_first', orange_first_letter)
    roles.register_local_role('red', red_role)
    roles.register_local_role('red_first', red_first_letter)
    roles.register_local_role('blue', blue_role)
    roles.register_local_role('blue_first', blue_first) 
    roles.register_local_role('yellow', yellow_role)
    roles.register_local_role('yellow_first', yellow_first_letter)

source_suffix = {
    '.rst': 'restructuredtext',
    '.txt': 'markdown',
    '.md': 'markdown',
}

# Configure Mermaid
mermaid_output_format = "raw"
mermaid_params = ["--theme", "forest", "--width", "900", "--backgroundColor", "transparent"]
