.. role:: ler-brand-name
   :class: red ler-display-name

.. rst-class:: ler-homepage

Welcome to :ler-brand-name:`ler` documentation!
===============================================

.. image:: _static/lerlogo.png
   :width: 220px
   :align: center
   :alt: ler logo

.. rubric:: :ler-brand-name:`ler` : :red_first:`LVK` (LIGO-Virgo-KAGRA) :red_first:`Event` (compact-binary mergers) :red_first:`Rate` calculator and simulator
   :class: ler-name

.. container:: ler-metadata

   .. raw:: html

      <div class="ler-badges">
        <a class="ler-badge ler-badge-link" href="https://pypi.org/project/ler/" target="_blank" rel="noopener noreferrer">PyPI v<span class="ler-pypi-version"></span></a>
        <a class="ler-badge ler-badge-link" href="https://doi.org/10.21105/joss.07420" target="_blank" rel="noopener noreferrer">JOSS 2026</a>
        <a class="ler-badge ler-badge-link" href="https://arxiv.org/abs/2407.07526" target="_blank" rel="noopener noreferrer">arXiv:2407.07526</a>
      </div>

``ler`` is a Python package that uses Monte Carlo simulations to generate populations of compact-binary gravitational-wave sources and estimate their detectable unlensed and strongly lensed event rates. It samples compact-binary sources and lens galaxies, applies strong-lensing selection, solves the lens equation to determine individual image properties, and accounts for detector selection effects to obtain detectable populations and event rates.

.. raw:: html

   <p class="ler-home-actions">
     <a class="sd-btn sd-btn-primary" href="#quick-start">Quick start</a>
     <a class="sd-btn sd-btn-outline-secondary" href="https://colab.research.google.com/drive/14OMlNVn-cbF6Cddu3NaKVPYNj96a13g6?usp=sharing" target="_blank" rel="noopener noreferrer">
       <svg class="ler-icon" viewBox="0 0 24 24" stroke-width="1.8"><polygon points="5 3 19 12 5 21 5 3"></polygon></svg>
       Try in Colab
     </a>
     <a class="sd-btn sd-btn-outline-secondary" href="https://github.com/hemantaph/ler" target="_blank" rel="noopener noreferrer">
       <svg class="ler-icon ler-icon-fill" viewBox="0 0 16 16"><path d="M8 0C3.58 0 0 3.58 0 8c0 3.54 2.29 6.53 5.47 7.59.4.07.55-.17.55-.38 0-.19-.01-.82-.01-1.49-2.01.37-2.53-.49-2.69-.94-.09-.23-.48-.94-.82-1.13-.28-.15-.68-.52-.01-.53.63-.01 1.08.58 1.23.82.72 1.21 1.87.87 2.33.66.07-.52.28-.87.51-1.07-1.78-.2-3.64-.89-3.64-3.95 0-.87.31-1.59.82-2.15-.08-.2-.36-1.02.08-2.12 0 0 .67-.21 2.2.82.64-.18 1.32-.27 2-.27.68 0 1.36.09 2 .27 1.53-1.04 2.2-.82 2.2-.82.44 1.1.16 1.92.08 2.12.51.56.82 1.27.82 2.15 0 3.07-1.87 3.75-3.65 3.95.29.25.54.73.54 1.48 0 1.07-.01 1.93-.01 2.2 0 .21.15.46.55.38A8.013 8.013 0 0016 8c0-4.42-3.58-8-8-8z"></path></svg>
       GitHub
     </a>
     <a class="sd-btn sd-btn-outline-secondary" href="https://pypi.org/project/ler/" target="_blank" rel="noopener noreferrer">
       <svg class="ler-icon" viewBox="0 0 24 24" stroke-width="1.8"><path d="M21 16V8a2 2 0 0 0-1-1.73l-7-4a2 2 0 0 0-2 0l-7 4A2 2 0 0 0 3 8v8a2 2 0 0 0 1 1.73l7 4a2 2 0 0 0 2 0l7-4A2 2 0 0 0 21 16z"></path><polyline points="3.27 6.96 12 12.01 20.73 6.96"></polyline><line x1="12" y1="22.08" x2="12" y2="12"></line></svg>
       Release v<span class="ler-pypi-version"></span>
     </a>
   </p>


.. raw:: html

   <p style="text-align: center;">
       <strong>Strong lensing of gravitational waves from a binary black hole merger by a foreground galaxy (schematic animation)</strong>
   </p>

.. raw:: html

   <div class="ler-lensing-banner">
       <iframe
           src="_static/gwlensing_banner.html"
           title="Strong gravitational lensing"
           style="width:100%; height:100%;
                  border:0; display:block;
                  pointer-events:none;">
       </iframe>
   </div>

.. rst-class:: ler-animation-credits

Animation credits: `Hemanta Ph. <https://ler.hemantaph.com/#term-Lensing-of-gravitational-waves>`__ and
`Xavier Garcia Sàbat <https://github.com/XxavierGarcia/gw-lensing-animation>`__.
See `Xavier’s project <https://xxaviergarcia.github.io/gw-lensing-animation/>`__ for a more detailed animation.

Explore the documentation
-------------------------

.. grid:: 1 1 2 2
   :gutter: 3
   :class-container: ler-explore-grid

   .. grid-item-card::
      :link: Installation
      :link-type: doc
      :class-card: ler-explore-card

      .. raw:: html

         <p class="ler-card-heading">
           <span class="ler-card-icon" aria-hidden="true">
             <svg viewBox="0 0 24 24" stroke-width="1.75"><rect x="3" y="4" width="18" height="16" rx="2"></rect><polyline points="7 9 11 12 7 15"></polyline><line x1="13" y1="15" x2="17" y2="15"></line></svg>
           </span>
           <strong>Getting started</strong>
         </p>

      Installation, environment setup, and your first simulation and rate calculation.

      Installation & quick start →

   .. grid-item-card::
      :link: tutorials
      :link-type: doc
      :class-card: ler-explore-card

      .. raw:: html

         <p class="ler-card-heading">
           <span class="ler-card-icon" aria-hidden="true">
             <svg viewBox="0 0 24 24" stroke-width="1.75"><path d="M2 3h6a4 4 0 0 1 4 4v14a3 3 0 0 0-3-3H2z"></path><path d="M22 3h-6a4 4 0 0 0-4 4v14a3 3 0 0 1 3-3h7z"></path></svg>
           </span>
           <strong>Tutorials and examples</strong>
         </p>

      Practical notebooks for population simulation and rate estimation.

      Explore examples →

   .. grid-item-card::
      :link: Summary
      :link-type: doc
      :class-card: ler-explore-card

      .. raw:: html

         <p class="ler-card-heading">
           <span class="ler-card-icon" aria-hidden="true">
             <svg viewBox="0 0 24 24" stroke-width="1.75"><path d="M18 4H6l6 8-6 8h12"></path></svg>
           </span>
           <strong>Scientific framework</strong>
         </p>

      Mathematical formulations, astrophysical models, and assumptions.

      Scientific methods →

   .. grid-item-card::
      :link: autoapi/ler/rates/index
      :link-type: doc
      :class-card: ler-explore-card

      .. raw:: html

         <p class="ler-card-heading">
           <span class="ler-card-icon" aria-hidden="true">
             <svg viewBox="0 0 24 24" stroke-width="1.75"><polyline points="16 18 22 12 16 6"></polyline><polyline points="8 6 2 12 8 18"></polyline><line x1="14" y1="4" x2="10" y2="20"></line></svg>
           </span>
           <strong>API reference</strong>
         </p>

      Classes, functions, parameters, and return values.

      Browse API →

.. _quick-start:

Quick start
-----------

Install ``ler`` from PyPI.

.. code-block:: bash

   pip install ler

``ler`` provides two main classes: ``LeR`` for unlensed and strongly
lensed GW populations, and ``GWRATES`` for generic GW populations
without lensing. Use ``GWRATES`` when lensing calculations are not
required, as it is more computationally efficient and uses less memory.

The following examples simulate 100,000 binary black hole mergers
per population and calculate their detectable event rates in
mergers per observer year.

.. tab-set::

   .. tab-item:: LeR (unlensed and lensed)

      .. code-block:: python

         from ler import LeR

         ler = LeR()

         # Simulate unlensed and strongly lensed populations
         unlensed = ler.unlensed_cbc_statistics(size=100000, resume=False)
         lensed = ler.lensed_cbc_statistics(size=100000, resume=False)

         # Calculate detectable event rates
         R_U, unlensed_detected = ler.unlensed_rate()
         R_L, lensed_detected = ler.lensed_rate()

         # Detectable unlensed-to-lensed rate ratio
         ratio = ler.rate_ratio()

   .. tab-item:: GWRATES (without lensing)

      .. code-block:: python

         from ler import GWRATES

         gwrates = GWRATES()

         # Simulate the GW population
         params = gwrates.gw_cbc_statistics(size=100000, resume=False)

         # Calculate the detectable event rate
         rate, detectable_params = gwrates.gw_rate()

For environment setup, standalone Python scripts and further
configuration, see :doc:`Installation`.

Example simulation results
--------------------------

.. figure:: _static/ler_results.svg
   :class: ler-results-figure
   :width: 95%
   :align: center
   :target: _static/ler_results.svg
   :alt: Source and lens redshifts, image configuration for an example lensed BBH, detectable populations, and predicted BBH and BNS rates for O4 and third-generation networks.

   The marked system connects the population redshift distributions to its
   lens configuration. Two of its four images satisfy the detection criterion.
   The table compares unlensed and lensed merger rates for the detector networks shown.

Research applications
---------------------

.. grid:: 1 1 2 2
   :gutter: 3
   :class-container: ler-app-grid

   .. grid-item::

      .. raw:: html

         <div class="ler-app-item">
           <h3 class="ler-card-heading">
             <span class="ler-card-icon" aria-hidden="true">
               <svg viewBox="0 0 24 24" stroke-width="1.75"><path d="M3 17l6-6 4 4 8-8"></path><polyline points="17 7 21 7 21 11"></polyline></svg>
             </span>
             <span>GW detection forecasts</span>
           </h3>
           <p>Estimate how many compact-binary mergers current and future detector networks can observe.</p>
         </div>

   .. grid-item::

      .. raw:: html

         <div class="ler-app-item">
           <h3 class="ler-card-heading">
             <span class="ler-card-icon" aria-hidden="true">
               <svg viewBox="0 0 24 24" stroke-width="1.75"><circle cx="6" cy="6" r="3"></circle><circle cx="18" cy="18" r="3"></circle><path d="M8.6 8.6L15.4 15.4"></path><circle cx="18" cy="6" r="2"></circle></svg>
             </span>
             <span>GW lensing searches</span>
           </h3>
           <p>Generate astrophysical distributions of magnifications and time delays for candidate lensing priors.</p>
         </div>

   .. grid-item::

      .. raw:: html

         <div class="ler-app-item">
           <h3 class="ler-card-heading">
             <span class="ler-card-icon" aria-hidden="true">
               <svg viewBox="0 0 24 24" stroke-width="1.75"><path d="M3 3v18h18"></path><circle cx="9" cy="13" r="1.5"></circle><circle cx="14" cy="9" r="1.5"></circle><circle cx="18" cy="15" r="1.5"></circle></svg>
             </span>
             <span>Population inference</span>
           </h3>
           <p>Use detection probabilities to construct <a href="examples/selection_function.html">selection functions for hierarchical Bayesian analyses</a>.</p>
         </div>

   .. grid-item::

      .. raw:: html

         <div class="ler-app-item">
           <h3 class="ler-card-heading">
             <span class="ler-card-icon" aria-hidden="true">
               <svg viewBox="0 0 24 24" stroke-width="1.75"><circle cx="12" cy="5" r="2.5"></circle><circle cx="6" cy="18" r="2.5"></circle><circle cx="18" cy="18" r="2.5"></circle><path d="M10.8 7.2L7.2 15.8M13.2 7.2l3.6 8.6"></path></svg>
             </span>
             <span>Multimessenger astronomy</span>
           </h3>
           <p>Adapt the detection criterion to study strongly lensed gamma-ray bursts and GW counterparts.</p>
         </div>

Citing ``ler``
--------------

Phurailatpam et al. (2026). *ler: LVK (LIGO-Virgo-KAGRA collaboration) event
(compact-binary mergers) rate calculator and simulator*. Journal of Open Source
Software, **11** (124), 7420.

.. raw:: html

   <p class="ler-cite-actions">
     <a class="sd-btn sd-btn-outline-secondary" href="https://doi.org/10.21105/joss.07420" target="_blank" rel="noopener noreferrer">
       <svg class="ler-icon" viewBox="0 0 24 24" stroke-width="1.8"><path d="M14 2H6a2 2 0 0 0-2 2v16a2 2 0 0 0 2 2h12a2 2 0 0 0 2-2V8z"></path><polyline points="14 2 14 8 20 8"></polyline></svg>
       JOSS Paper (10.21105/joss.07420)
     </a>
     <a class="sd-btn sd-btn-outline-secondary" href="https://arxiv.org/abs/2407.07526" target="_blank" rel="noopener noreferrer">
       <svg class="ler-icon" viewBox="0 0 24 24" stroke-width="1.8"><path d="M4 19.5A2.5 2.5 0 0 1 6.5 17H20"></path><path d="M6.5 2H20v20H6.5A2.5 2.5 0 0 1 4 19.5v-15A2.5 2.5 0 0 1 6.5 2z"></path></svg>
       arXiv:2407.07526
     </a>
   </p>

.. dropdown:: BibTeX

   .. code-block:: bibtex

      @article{Phurailatpam2026ler,
        author  = {Phurailatpam, Hemantakumar and More, Anupreeta and Narola, Harsh
                   and Ng, Leo C. Y. and Janquart, Justin and Van Den Broeck, Chris
                   and Hannuksela, Otto Akseli and Singh, Neha and Keitel, David},
        title   = {ler: {LVK} ({LIGO-Virgo-KAGRA} collaboration) event
                   (compact-binary mergers) rate calculator and simulator},
        journal = {Journal of Open Source Software},
        year    = {2026},
        volume  = {11},
        number  = {124},
        pages   = {7420},
        doi     = {10.21105/joss.07420}
      }

Development and contributions
-----------------------------

**Main developer:** `Hemantakumar Phurailatpam <https://hemantaph.com>`_

**Contributors:** Anupreeta More, Harsh Narola, Leo C. Y. Ng, Justin Janquart,
Chris Van Den Broeck, Otto Akseli Hannuksela, Neha Singh, and David Keitel.

.. raw:: html

   <p class="ler-dev-actions">
     <a class="sd-btn sd-btn-outline-secondary" href="https://github.com/hemantaph/ler" target="_blank" rel="noopener noreferrer">
       <svg class="ler-icon ler-icon-fill" viewBox="0 0 16 16"><path d="M8 0C3.58 0 0 3.58 0 8c0 3.54 2.29 6.53 5.47 7.59.4.07.55-.17.55-.38 0-.19-.01-.82-.01-1.49-2.01.37-2.53-.49-2.69-.94-.09-.23-.48-.94-.82-1.13-.28-.15-.68-.52-.01-.53.63-.01 1.08.58 1.23.82.72 1.21 1.87.87 2.33.66.07-.52.28-.87.51-1.07-1.78-.2-3.64-.89-3.64-3.95 0-.87.31-1.59.82-2.15-.08-.2-.36-1.02.08-2.12 0 0 .67-.21 2.2.82.64-.18 1.32-.27 2-.27.68 0 1.36.09 2 .27 1.53-1.04 2.2-.82 2.2-.82.44 1.1.16 1.92.08 2.12.51.56.82 1.27.82 2.15 0 3.07-1.87 3.75-3.65 3.95.29.25.54.73.54 1.48 0 1.07-.01 1.93-.01 2.2 0 .21.15.46.55.38A8.013 8.013 0 0016 8c0-4.42-3.58-8-8-8z"></path></svg>
       Source code
     </a>
     <a class="sd-btn sd-btn-outline-secondary" href="https://github.com/hemantaph/ler/issues" target="_blank" rel="noopener noreferrer">
       <svg class="ler-icon" viewBox="0 0 24 24" stroke-width="1.8"><circle cx="12" cy="12" r="10"></circle><line x1="12" y1="8" x2="12" y2="12"></line><line x1="12" y1="16" x2="12.01" y2="16"></line></svg>
       Report an issue
     </a>
     <a class="sd-btn sd-btn-outline-secondary" href="https://pypi.org/project/ler/" target="_blank" rel="noopener noreferrer">
       <svg class="ler-icon" viewBox="0 0 24 24" stroke-width="1.8"><path d="M21 16V8a2 2 0 0 0-1-1.73l-7-4a2 2 0 0 0-2 0l-7 4A2 2 0 0 0 3 8v8a2 2 0 0 0 1 1.73l7 4a2 2 0 0 0 2 0l7-4A2 2 0 0 0 21 16z"></path></svg>
       PyPI
     </a>
   </p>

Background image [#jwst-background]_.

.. [#jwst-background] `Webb’s First Deep Field (NIRCam) <https://esawebb.org/images/weic2209a/>`_
   shows distant galaxies magnified and distorted into arcs by gravitational lensing
   from the foreground galaxy cluster SMACS 0723.
   Credit: NASA, ESA, CSA, and STScI.

.. _glossary:

.. dropdown:: Scientific background and glossary

   .. glossary::

      Gravitational waves

         Ripples in the fabric of spacetime, first predicted by Albert Einstein in his theory of General Relativity in 1916. They are created by some of the most violent and energetic events in the universe, such as the collision of black holes, the merging of neutron stars, or supernova explosions. These waves travel outward from their source at the speed of light, carrying information about their origins and the nature of gravity itself.

         For a century, gravitational waves remained a theoretical prediction. It wasn't until 2015 that the LIGO and Virgo collaborations made the first direct detection, an achievement that earned the 2017 Nobel Prize in Physics and opened an entirely new way of observing the cosmos.

         .. raw:: html

            <div style="text-align:center;">
            <img src="_static/gw.gif" width="90%" alt="Animation of GW propagation">
             <div style="text-align:left; max-width:90%; margin: 0 auto;">
               <p style="font-size: 0.9em; font-family: Arial, sans-serif; line-height: 1.5em;">
                  Animation showing the propagation of gravitational waves from inspiraling binary black holes. As the waves travel, they stretch and squeeze spacetime in their path. <em>Source: <a href="https://community.wolfram.com/groups/-/m/t/790989">Jeffrey Bryant, Wolfram | Alpha, LLC.</a>.</em>
               </p>
            </div>
            </div>



      Lensing of gravitational waves

         A process similar to the gravitational lensing of light, where gravitational waves emitted from distant astrophysical events are bent and split (strong-lensing case) into multiple images by the gravity of intervening massive objects, such as galaxies and galaxy clusters. This can magnify and change the arrival time of the gravitational waves.

         .. raw:: html

            <div style="text-align: center; margin-bottom: 2em;">
            <iframe src="_static/gwlensing.html"
               width="90%"
               height="500"
               frameborder="0"></iframe>
            <div style="text-align:left; max-width:600px; margin: 0 auto;">
               <p style="font-size: 0.9em; font-family: Arial, sans-serif; line-height: 1.5em;">
                  Interactive animation showing the lensing of gravitational waves by a massive object.
               </p>
            </div>
            </div>



         .. raw:: html

            <div style="text-align:center;">
            <img src="_static/Light_Bending.gif" width="90%" alt="Animation of light bending">
             <div style="text-align:left; max-width:90%; margin: 0 auto;">
               <p style="font-size: 0.9em; font-family: Arial, sans-serif; line-height: 1.5em;">
                  Animation showing the bending of light by a massive object. <em>Source: <a href="https://science.nasa.gov/universe/how-gravity-warps-light/">NASA, ESA, and Goddard Space Flight Center/K. Jackson.</a>.</em>
               </p>
            </div>
            </div>



      Rate calculation and statistics

         In the context of astrophysics and gravitational wave science, rate calculation involves predicting the frequency of events such as compact-binary mergers based on observed data and theoretical models. Statistical methods are used to analyze and interpret the data, estimate parameters, and test hypotheses.

         .. raw:: html

            <div style="text-align:center;">
            <img src="_static/Merger_rate_density_and_PDF_of_redshift.png" width="90%" alt="BBH Merger rate density">
             <div style="text-align:left; max-width:90%; margin: 0 auto;">
               <p style="font-size: 0.9em; font-family: Arial, sans-serif; line-height: 1.5em;">
                  Figure showing the merger rate density of binary black hole (BBH) mergers as a function of redshift. <em>Source: <a href="analytical_formulation_unlensed.html">generated by the <code>ler</code> package.</a>.</em>
               </p>
            </div>
            </div>

         The ``ler`` package efficiently computes detectable event rates for large-scale astrophysical simulations, supporting both lensed and unlensed gravitational wave events.

.. toctree::
   :hidden:
   :maxdepth: 2
   :caption: Contents:

   Installation

   Summary
   Simulation workflow <code_overview>

.. toctree::
   :hidden:
   :maxdepth: 2
   :caption: Analytical formulation

   Unlensed event rates <analytical_formulation_unlensed>
   Strongly lensed event rates <analytical_formulation_lensed>
   Results <results>
   
.. toctree::
   :hidden:
   :maxdepth: 2
   :caption: API:

   autoapi/ler/rates/index
   autoapi/ler/gw_source_population/index
   autoapi/ler/lens_galaxy_population/index
   autoapi/ler/image_properties/index
   autoapi/ler/utils/index
   
.. toctree::
   :hidden:
   :maxdepth: 2
   :caption: Examples:

   tutorials
   examples/LeR_short_examples
   examples/GWRATES_complete_examples
   examples/LeR_custom_functions
   examples/LeR_advanced_sampling
   examples/LeR_model_uncertainty
   examples/selection_function

.. toctree::
   :hidden:

   contributing
