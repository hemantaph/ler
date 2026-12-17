===============
Getting Started
===============

Requirements
============

``ler`` requires Python 3.10 or later (Python 3.11 is recommended).
It supports multiprocessing to accelerate Monte Carlo simulations
and numerical calculations.

Installation
============

.. tab-set::

   .. tab-item:: uv (recommended)

      Install `uv <https://docs.astral.sh/uv/getting-started/installation/>`_
      if not already installed (macOS and Linux):

      .. code-block:: bash

         curl -LsSf https://astral.sh/uv/install.sh | sh

      Create and initialise a project:

      .. code-block:: bash

         mkdir ler-project
         cd ler-project
         uv init --python 3.11

      If you already have a project directory, initialise the
      project there. This is only required once per project.

      Install ler:

      .. code-block:: bash

         uv add ler

      uv automatically creates and manages the virtual
      environment and project dependencies.

   .. tab-item:: pip

      Create and activate an environment using either Python's
      built-in ``venv`` or Conda.

      .. tab-set::

         .. tab-item:: Python (venv)

            .. code-block:: bash

               python3.11 -m venv .venv
               source .venv/bin/activate

         .. tab-item:: Conda

            .. code-block:: bash

               conda create -n ler-env python=3.11
               conda activate ler-env

      Install ler:

      .. code-block:: bash

         pip install ler


Verify installation
===================

Check that ler is installed and can be imported successfully.

.. tab-set::

   .. tab-item:: uv

      .. code-block:: bash

         uv run python -c "import ler; print(f'Installation of ler v{ler.__version__} successful')"

   .. tab-item:: pip

      .. code-block:: bash

         python -c "import ler; print(f'Installation of ler v{ler.__version__} successful')"


First rate calculation
======================

``ler`` provides two main classes for simulating compact-binary
gravitational-wave populations and estimating their detectable event rates:

* ``LeR``: Simulates both unlensed and strongly lensed GW populations
  and calculates their detectable event rates.
* ``GWRATES``: Simulates generic GW populations without considering
  lensing. It is more computationally efficient and requires less memory
  when lensing calculations are not needed.

The following examples simulate binary black hole (BBH) populations
using the default astrophysical models and detector configuration.

Save the following code as ``simulation.py``:

.. tab-set::

   .. tab-item:: LeR (unlensed and lensed)

      .. code-block:: python

         from ler.rates import LeR


         def main():

             ler = LeR(
                 npool=4,
                 event_type="BBH",
             )

             # Simulate unlensed and strongly lensed populations
             # Default sample size: 100,000 per population
             # The simulated events are saved in json files
             unlensed = ler.unlensed_cbc_statistics(resume=False)
             lensed = ler.lensed_cbc_statistics(resume=False)

             # Calculate detectable event rates
             R_U, unlensed_detected = ler.unlensed_rate(unlensed_param=unlensed)
             R_L, lensed_detected = ler.lensed_rate(lensed_param=lensed)

             print("\n")
             print(f"Unlensed rate: {R_U:.4f} events/year")
             print(f"Lensed rate: {R_L:.4f} events/year")
             print(f"Unlensed-to-Lensed rate ratio: {R_U/R_L:.4f}")


         if __name__ == "__main__":
             main()

   .. tab-item:: GWRATES (without lensing)

      .. code-block:: python

         from ler.rates import GWRATES


         def main():

             gwrates = GWRATES(
                 npool=4,
                 event_type="BBH",
             )

             # Simulate the GW population
             # Default sample size: 100,000
             # The simulated events are saved in json files
             params = gwrates.gw_cbc_statistics(resume=False)

             # Calculate the detectable event rate
             rate, detectable_params = gwrates.gw_rate(gw_param=params)

             print("\n")
             print(f"Detectable rate: {rate:.4f} events/year")


         if __name__ == "__main__":
             main()

Run the script from your project directory:

.. tab-set::

   .. tab-item:: uv

      .. code-block:: bash

         uv run python simulation.py

      Alternatively, activate the virtual environment manually
      (macOS and Linux):

      .. code-block:: bash

         source .venv/bin/activate
         python simulation.py

   .. tab-item:: pip

      .. code-block:: bash

         python simulation.py

Simulation outputs
==================

By default, ``ler`` stores the simulation results in the
``ler_data/`` directory and numerical interpolators in the
``interpolator_json/`` directory.

.. tab-set::

   .. tab-item:: LeR

      .. list-table::
         :header-rows: 1
         :widths: 50 50

         * - File
           - Contents
         * - ``ler_params.json``
           - Simulation settings and calculated event rates.
         * - ``unlensed_param.json``
           - Simulated unlensed population.
         * - ``unlensed_param_detectable.json``
           - Detectable unlensed population.
         * - ``lensed_param.json``
           - Simulated strongly lensed population.
         * - ``lensed_param_detectable.json``
           - Detectable strongly lensed population.

   .. tab-item:: GWRATES

      .. list-table::
         :header-rows: 1
         :widths: 50 50

         * - File
           - Contents
         * - ``gwrates_params.json``
           - Simulation settings and calculated event rate.
         * - ``gw_param.json``
           - Simulated GW population.
         * - ``gw_param_detectable.json``
           - Detectable GW population.

The output and interpolator directories can be specified using
``ler_directory`` and ``interpolator_directory``, respectively,
when initialising either class.

.. note::

   The first execution may take longer due to numerical
   initialisation and JIT compilation. Simulation results are
   stored in the ``ler_data`` directory by default.

   The small sample size in this example is intended to demonstrate
   the workflow rather than produce a statistically converged
   rate estimate.


Basic configuration
===================

The simulation can be configured through the arguments of the
``LeR`` class and its methods.

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Parameter
     - Description
   * - ``npool``
     - Number of worker processes.
   * - ``event_type``
     - Compact-binary population (BBH, BNS or NSBH).
   * - ``z_min``, ``z_max``
     - Source redshift range.
   * - ``size``
     - Number of Monte Carlo samples.
   * - ``batch_size``
     - Number of samples generated per batch.
   * - ``lens_type``
     - Gravitational lens population model.
   * - ``ler_directory``
     - Directory for simulation outputs.

Further configuration includes source population models,
cosmology, lens population models, detector networks and
detection criteria. These are covered in the tutorials.


Next steps
==========

* :doc:`examples/LeR_short_examples`:
  Simulate unlensed and strongly lensed populations and
  calculate their detectable event rates.

* :doc:`examples/GWRATES_complete_examples`:
  Perform unlensed compact-binary population simulations
  and rate calculations.

* :doc:`examples/LeR_custom_functions`:
  Configure custom population models and detection functions.

* :doc:`tutorials`:
  Explore all tutorials and examples.


.. _dependencies:

Troubleshooting
===============

Multiprocessing
---------------

When running ler as a Python script, place the simulation
inside a function and use the ``if __name__ == "__main__":``
guard, as demonstrated above.

This is particularly important on platforms that use
the spawn multiprocessing start method.

Dependency installation
-----------------------

If you encounter dependency installation issues, particularly
on ARM64 architectures such as Apple Silicon, consider
using a Conda environment.

For Numba-related installation issues, Numba can also be
installed through conda-forge:

.. code-block:: bash

   conda install -c conda-forge numba

If the problem persists, report it through the
`GitHub issue tracker <https://github.com/hemantaph/ler/issues>`_.


.. _development:

Development and contributions
=============================

For source installation, package development, testing,
and contributing to ``ler``, see :doc:`contributing`.