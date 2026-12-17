.. _contributing:

============
Contributing
============

Contributions to ``ler`` are welcome, including bug fixes, documentation,
examples, tests, scientific models, numerical algorithms and new modules.
For substantial changes, open a `GitHub issue
<https://github.com/hemantaph/ler/issues>`_ first to discuss the proposed work.

Development setup
=================

Fork and clone
--------------

Fork the `ler repository <https://github.com/hemantaph/ler>`_ on GitHub,
then clone your fork. Replace ``YOUR_USERNAME`` with your GitHub username.

.. code-block:: bash

   git clone https://github.com/YOUR_USERNAME/ler.git
   cd ler
   git remote add upstream https://github.com/hemantaph/ler.git
   git switch main
   git pull --ff-only upstream main
   git switch -c my-change

Here, ``origin`` is your fork and ``upstream`` is the original repository.
Use a separate, descriptively named branch for each contribution.

Python environment
------------------

Python 3.10 or later is required (Python 3.11 is recommended).

.. tab-set::

   .. tab-item:: uv (recommended)

      Install `uv <https://docs.astral.sh/uv/getting-started/installation/>`_
      if necessary, then run from the repository root:

      .. code-block:: bash

         uv sync --python 3.11 --extra dev --extra docs

   .. tab-item:: pip

      .. tab-set::

         .. tab-item:: Python (venv)

            .. code-block:: bash

               python3.11 -m venv .venv
               source .venv/bin/activate

         .. tab-item:: Conda

            .. code-block:: bash

               conda create -n ler-dev python=3.11
               conda activate ler-dev

      .. code-block:: bash

         python -m pip install -e ".[dev,docs]"

Both approaches install ``ler`` in editable mode, so source-code changes
are available without reinstalling the package after each edit.

Recreating a reference environment
----------------------------------

The repository also provides ``requirements.txt`` and ``environment.yml``
for developers who prefer pip or Conda. These are snapshots of an environment
exported on macOS on 17 December 2026, rather than the minimum requirements
of ``ler``. For routine development, use the installation methods above.

.. tab-set::

   .. tab-item:: requirements.txt (pip)

      In a fresh Python 3.11 environment, run:

      .. code-block:: bash

         python -m pip install -r requirements.txt
         python -m pip install -e ".[dev,docs]"
         python -m pip check

      If the exported file contains a local ``file://`` reference for
      ``packaging``, replace that entry with ``packaging==26.4`` before
      installation.

   .. tab-item:: environment.yml (Conda)

      .. code-block:: bash

         conda env create -n ler-dev -f environment.yml
         conda activate ler-dev
         python -m pip install -e ".[dev,docs]"
         python -m pip check

      The exported Conda environment includes macOS-specific build identifiers
      and may not resolve on other operating systems or architectures. Use
      the standard development setup above if this occurs.

Both snapshots include a released version of ``ler``. The subsequent
editable installation ensures that development uses the local source code.
Installing the development and documentation extras may change some of the
pinned dependencies. ``pyproject.toml`` remains the authoritative package
dependency specification, and ``uv.lock`` is used for uv-based environments.

Making changes
==============

Keep changes focused, follow existing naming and NumPy-style docstring
conventions, and update tests and documentation when behaviour changes.
Avoid unrelated formatting changes or changing scientific defaults without
a documented justification.

For new scientific models, functions, algorithms or modules, see
:doc:`extending_ler` for the package architecture, model interfaces,
Numba acceleration, interpolation and scientific validation guidelines.

Testing and documentation
=========================

Run the relevant tests and check your changes before submitting a pull
request. From the repository root:

.. tab-set::

   .. tab-item:: uv

      .. code-block:: bash

         uv run pytest tests/ --tb=short
         uv run ruff check .
         uv run ruff format --check .
         uv run sphinx-build -b html docs docs/_build/html

   .. tab-item:: pip

      .. code-block:: bash

         python -m pytest tests/ --tb=short
         python -m ruff check .
         python -m ruff format --check .
         python -m sphinx -b html docs docs/_build/html

Add ``--run-slow`` to the pytest command when changing computationally
intensive numerical routines. Inspect ``docs/_build/html/index.html``
after documentation changes.

Submitting a pull request
=========================

Review, commit and push your changes to your fork:

.. code-block:: bash

   git status
   git diff
   git add -p
   git diff --cached
   git commit -m "Describe the change"
   git push -u origin my-change

Use ``git add path/to/new_file.py`` to stage new files before committing.
On GitHub, open **Compare & pull request** and select ``hemantaph/ler:main``
as the base and your fork's development branch as the head. Describe the
change, tests, scientific validation and relevant issue, then create the
pull request. Review feedback can be addressed by committing and pushing
additional changes to the same branch; the pull request updates automatically.

Keeping your fork up to date
============================

Before starting another contribution, synchronise your local main branch
and fork:

.. code-block:: bash

   git switch main
   git pull --ff-only upstream main
   git push origin main

If necessary, update an existing development branch with ``git fetch upstream``
followed by ``git merge upstream/main`` while on that branch. Resolve any
conflicts, stage the resolved files, complete the merge and rerun tests
before pushing. Commit or stash local changes before switching branches.
See the `GitHub guide to working with forks
<https://docs.github.com/en/pull-requests/collaborating-with-pull-requests/working-with-forks>`_
for more details.

Reporting issues and citation
=============================

Use the `issue tracker <https://github.com/hemantaph/ler/issues>`_ for bugs,
feature requests and questions. Include the ler version, Python version,
operating system, minimal reproducible example, traceback and relevant
scientific assumptions or references. Please be respectful and constructive
in project discussions. If you use ``ler`` in research, cite the software
as described in the `project repository <https://github.com/hemantaph/ler>`_.

Extending ler
=============

For developers interested in adding new scientific models,
functions, algorithms or modules, see :doc:`extending_ler`.
This guide covers the package architecture, model integration,
interpolation, sampling and Numba-based numerical acceleration.

.. toctree::
   :hidden:

   extending_ler
