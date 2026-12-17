.. _extending_ler:

=============
Extending ler
=============

This guide describes how to add scientific models, numerical functions,
algorithms and modules to ``ler``. See :doc:`contributing` for the development
environment, testing and pull-request workflow.

Code architecture
=================

Most model-specific calculations are implemented as functions in Python
modules, separate from the classes that expose them to users. The classes
handle model selection, default parameters, interpolation grids, numerical
precomputation, sampler initialisation and simulation coordination. Some
numerical routines also reside directly in class methods.

.. figure:: _static/ler_architecture.svg
   :width: 100%
   :align: center
   :alt: Public rate calculators connect to population and interface classes, which use scientific model functions and numerical utilities.

   Simplified separation of responsibilities, not a strict class inheritance diagram.

``GWRATES`` inherits from ``CBCSourceParameterDistribution``, which inherits
from ``CBCSourceRedshiftDistribution``. ``LeR`` inherits from
``LensGalaxyParameterDistribution``, which combines the source population,
``ImageProperties`` and ``OpticalDepth`` classes. Source-model extensions
can therefore be shared by both rate calculators. See :doc:`code_overview`
for the simulation workflow.

Where to add a model
====================

Paths below are relative to the ``ler/`` package directory.

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - Extension
     - Model implementation and interface
   * - Merger-rate density
     - ``gw_source_population/prior_functions.py`` and
       ``sfr_with_time_delay.py``; ``CBCSourceRedshiftDistribution``.
   * - Mass, spin and other source priors
     - ``gw_source_population/prior_functions.py``,
       ``powerlaw_plus_peak.py``, ``broken_powerlaw_plus_2peaks.py``;
       ``CBCSourceParameterDistribution``.
   * - Lens galaxy population and optical depth
     - ``lens_galaxy_population/sampler_functions.py``,
       ``lens_functions.py``; ``OpticalDepth``.
   * - Strong-lensing selection
     - ``lens_galaxy_population/optical_depth.py``,
       ``sampler_functions.py``, ``cross_section_interpolator.py``;
       ``LensGalaxyParameterDistribution``.
   * - Cross-sections and image properties
     - ``image_properties/cross_section_njit.py``,
       ``epl_shear_njit.py``, ``sample_caustic_points_njit.py``;
       ``ImageProperties`` and ``OpticalDepth``.
   * - Detection and rates
     - ``rates/ler.py``, ``rates/gwrates.py``,
       ``image_properties/image_properties.py``; ``pdet_finder``
       and rate calculation interfaces.
   * - Shared numerical utilities
     - ``utils/function_interpolation.py`` (``FunctionConditioning``),
       ``utils/utils.py`` and ``utils/cosmological_conversions.py``.

Adding a built-in model
=======================

1. **Implement the model function** in the relevant Python module, or use
   a dedicated module for a substantial model. Keep the physical prescription
   independent of class state and file I/O where possible. Document its
   parameters, units, domain, assumptions and references.
2. **Expose it through the relevant class.** Follow a comparable existing
   method to merge parameter overrides, prepare grids and initialise the
   numerical representation. Preserve the ``get_attribute`` convention where
   used: return the conditioned object when true, and evaluated values or
   samples otherwise.
3. **Register the model and defaults.** Use the relevant availability
   dictionary (``available_merger_rate_density_model``,
   ``available_gw_prior``, ``available_gw_functions``,
   ``available_lens_priors``, ``available_lens_functions`` or
   ``available_image_properties_functions``). Check the corresponding
   setters, categorisation and initialisation routines. Registration alone
   may not be sufficient for a new algorithm or lens type.
4. **Test and document the public interface.** Check selection by model name,
   parameter overrides, array shapes, units and the complete simulation path.
   Keep existing defaults unchanged unless the change is explicitly agreed.

For a concrete built-in model template, see
``merger_rate_density_bbh_oguri2018_function`` in
`prior_functions.py <https://github.com/hemantaph/ler/blob/main/ler/gw_source_population/prior_functions.py>`_
and the corresponding ``merger_rate_density_bbh_oguri2018`` method and
model registry in `cbc_source_redshift_distribution.py
<https://github.com/hemantaph/ler/blob/main/ler/gw_source_population/cbc_source_redshift_distribution.py>`_.
For mass distributions, follow the corresponding function and class method
for ``powerlaw_plus_peak``.

Numba acceleration
==================

New computationally intensive model functions should preferably be
compatible with Numba's ``@njit`` (nopython mode). Keep numerical kernels
separate from Python-level configuration, caching, file I/O and object
management. Use NumPy operations supported by Numba and explicit numeric
arguments instead of passing class instances or arbitrary Python objects.

If a model requires SciPy, Astropy or another unsupported operation,
perform that computation outside the JIT-compiled kernel where practical
and interpolate the result for repeated evaluations. Retain a compatible
Python execution path when necessary. Use ``parallel=True`` and ``prange``
only for suitable independent operations; avoid nested parallelism and
CPU oversubscription. Validate numerical accuracy before using ``fastmath``.
Benchmark after JIT warm-up and compare against the reference implementation.

Function conditioning
=====================

``FunctionConditioning`` prepares reusable numerical representations of
model functions or tabulated values. Depending on the options, it generates
interpolation coefficients, PDF normalisation constants and CDF data for
inverse-transform sampling. The numerical data are cached in JSON files.

The following illustrates an unnormalised density proportional to ``x**2``
on [0, 1]. It is a numerical example, not an astrophysical model.

.. code-block:: python

   import numpy as np
   from numba import njit
   from ler.utils import FunctionConditioning


   @njit
   def density(x):
       return x**2


   grid = np.linspace(0.0, 1.0, 500)
   model = FunctionConditioning(
       function=density,
       x_array=grid,
       non_negative_function=True,
       identifier_dict=dict(model="example_x_squared", x_min=0.0,
                            x_max=1.0, resolution=500, cdf_size=500),
       sub_directory="examples",
       name="example_x_squared",
       create_function=True,
       create_pdf=True,
       create_rvs=True,
       callback="rvs",
       cdf_size=500,
   )

   values = model.function(grid)
   pdf = model.pdf(grid)
   samples = model.rvs(1000)

``function`` evaluates the model with its original normalisation, ``pdf``
returns the normalised density, and ``rvs`` draws random samples. For a
conditional distribution, supply ``conditioned_y_array`` and use the
corresponding ``pdf(x, y)`` and ``rvs(size, y)`` operations. CDF data are
used internally; a public ``cdf()`` method is not required. An inverse
function can be requested separately where mathematically appropriate.

Include all relevant hyperparameters, bounds, numerical resolutions and
cosmological assumptions in ``identifier_dict``. Use a distinct identifier
for new or modified models, and regenerate incompatible cached data.
Physical merger-rate and lens number densities must retain their absolute
normalisations; normalised PDFs alone are insufficient for absolute rates.

Custom models and new modules
=============================

Prototype models using the existing public configuration interfaces before
adding built-in support:

* ``gw_priors`` and ``gw_priors_params`` for source priors;
  ``gw_functions`` and ``gw_functions_params`` for GW-related functions.
* ``lens_priors`` and ``lens_priors_params`` for lens distributions;
  ``lens_functions`` and ``lens_functions_params`` for lens-related functions.
* ``pdet_finder`` for custom detection calculations.

For example, custom primary-mass samplers can be callables accepting
``size``. Custom lens priors require compatible sampling and density
operations (``rvs`` and ``pdf``); velocity-dispersion models also require
physical number-density evaluation through ``function``. Check the relevant
setter and sampler signatures: not every interface accepts arbitrary callables.
See :doc:`examples/LeR_custom_functions` for worked examples.

For a new module, reuse the existing classes and numerical utilities rather
than duplicating the simulation workflow. Update ``__init__.py`` exports if
needed and the package list in ``pyproject.toml`` if adding a subpackage.
For a new lens model, ensure that optical depth, cross-section weighting,
source-position sampling, lens-equation solutions and image-level detector
selection describe a consistent model. Avoid applying strong-lensing
selection twice.

Scientific validation
=====================

Add unit tests in ``tests/unit/`` and relevant integration tests in
``tests/integration/``. Check, where applicable:

* Physical units, parameter bounds, normalisation and limiting cases.
* PDF non-negativity, CDF monotonicity and agreement of samples with the
  target distribution, including conditional distributions.
* Interpolation accuracy and convergence with grid and CDF resolution.
* Agreement of optical depths, cross-sections and image properties with
  analytical limits, published results or independent numerical calculations.
* Consistent source-frame and detector-frame quantities, strong-lensing
  and detector selection, and Monte Carlo rate convergence.
* Compatibility with existing defaults, output formats, cached data and
  serial, Numba or multiprocessing execution paths as applicable.

Include scientific references, a reproducible example, relevant numerical
tolerances and validation results in the pull request. See :doc:`contributing`
for test and documentation build commands.
