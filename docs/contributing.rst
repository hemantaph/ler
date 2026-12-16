.. _contributing:

============
Contributing
============

Contributions to ``ler`` are welcome. These include bug fixes, documentation
improvements, examples, tests, new scientific models and performance
improvements. For substantial changes, please open a GitHub issue first to
discuss the scope and avoid duplicated work.

Development setup
=================

Fork the `ler repository <https://github.com/hemantaph/ler>`_ on GitHub,
clone your fork and create a branch for your changes. Replace
``YOUR_USERNAME`` with your GitHub username.

.. code-block:: bash

   git clone https://github.com/YOUR_USERNAME/ler.git
   cd ler
   git checkout -b my-change

Python 3.10 or later is required (Python 3.11 is recommended).

.. tab-set::

   .. tab-item:: uv (recommended)

      Install `uv <https://docs.astral.sh/uv/getting-started/installation/>`_
      if it is not already installed. From the repository root:

      .. code-block:: bash

         uv sync --python 3.11 --extra dev

      This creates a virtual environment and installs ``ler`` in editable
      mode along with its development dependencies.

   .. tab-item:: pip

      Create and activate a Python or Conda environment.

      .. tab-set::

         .. tab-item:: Python (venv)

            .. code-block:: bash

               python3.11 -m venv .venv
               source .venv/bin/activate

         .. tab-item:: Conda

            .. code-block:: bash

               conda create -n ler-dev python=3.11
               conda activate ler-dev

      Install ``ler`` in editable mode with its development dependencies:

      .. code-block:: bash

         python -m pip install -e ".[dev]"

Editable installation allows changes to the source code to take effect without
reinstalling the package after each edit.

Making changes
==============

* Keep changes focused on the issue being addressed.
* Follow the existing code style and naming conventions.
* Document new or modified public functions, including parameters, return
  values and relevant units.
* For scientific or numerical changes, explain the assumptions, cite relevant
  references where appropriate, and include validation against analytical
  results, published results or established numerical calculations as applicable.
* Add or update tests and documentation when behaviour changes.

Running tests
=============

Run the test suite from the repository root before submitting a pull request.

.. tab-set::

   .. tab-item:: uv

      .. code-block:: bash

         uv run pytest tests/ --tb=short

   .. tab-item:: pip

      .. code-block:: bash

         python -m pytest tests/ --tb=short

For changes affecting computationally intensive numerical routines, also run
the slow tests by adding the ``--run-slow`` option. These tests are skipped
in the default test run.

Code quality
============

The development dependencies include Ruff for linting and formatting.
Check your changes before submitting them:

.. tab-set::

   .. tab-item:: uv

      .. code-block:: bash

         uv run ruff check .
         uv run ruff format --check .

   .. tab-item:: pip

      .. code-block:: bash

         python -m ruff check .
         python -m ruff format --check .

Avoid unrelated formatting changes in a pull request.

Building the documentation
==========================

The documentation is built with Sphinx. Source files and example notebooks
are located in the ``docs/`` directory. Install the documentation dependencies
and build the HTML pages from the repository root.

.. tab-set::

   .. tab-item:: uv

      .. code-block:: bash

         uv sync --extra dev --extra docs
         uv run sphinx-build -b html docs docs/_build/html

   .. tab-item:: pip

      .. code-block:: bash

         python -m pip install -e ".[dev,docs]"
         python -m sphinx -b html docs docs/_build/html

Open ``docs/_build/html/index.html`` in a web browser to inspect the result.

Submitting a pull request
=========================

Commit and push your changes to your fork:

.. code-block:: bash

   git add -p
   git commit -m "Describe the change"
   git push -u origin my-change

Open a pull request against the main branch of the
`ler repository <https://github.com/hemantaph/ler>`_. Describe the problem,
the proposed solution, and the tests or scientific validation performed.
Link the relevant issue, if one exists.

Reporting issues and seeking support
====================================

Use the `GitHub issue tracker <https://github.com/hemantaph/ler/issues>`_ for
bug reports, feature requests and questions. Before opening an issue, check the
existing issues and :doc:`tutorials`.

When reporting a problem, include the following where applicable:

* The installed ``ler`` version, Python version and operating system.
* A minimal reproducible example and the full error traceback.
* Relevant input files, simulation settings and random seeds.
* For unexpected scientific results, the assumed models, expected behaviour
  and relevant references.

Community guidelines
====================

Please be respectful and constructive in project discussions. Contributions
from people with different backgrounds and experience levels are welcome.
Harassment, personal attacks and exclusionary behaviour are not acceptable.

Citing ler
==========

If you use ``ler`` in your research, please cite the software as described
in the `project repository <https://github.com/hemantaph/ler>`_.
