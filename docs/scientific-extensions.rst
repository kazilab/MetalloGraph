Scientific Extensions
=====================

MetalloGraph includes several domain modules beyond the core graph engine and
reference graph. These modules are designed to support downstream toxicology,
pharmacogenomics, and translational workflows without forcing users into the
interactive app.

Population Pharmacogenomics
---------------------------

Use :mod:`MetalloGraph.population_genomics` to inspect allele frequencies,
compare population-specific risk profiles, and build population-aware panels.

.. code-block:: python

   from MetalloGraph import Population, build_population_aware_panel, get_population_risk_profiles

   panel = build_population_aware_panel(Population.EAS)
   profiles = get_population_risk_profiles(population=Population.EAS, metal="Arsenic")

This module is demonstrated in ``examples/population_and_tissue_demo.py``.

Tissue-Specific Subgraphs
-------------------------

Use :mod:`MetalloGraph.tissue_subgraphs` to focus a graph on tissue-relevant
enzymes and compare tissue-specific pathway capacity.

.. code-block:: python

   from MetalloGraph import TissueType, extract_tissue_subgraph, compare_tissue_metabolism

   liver_view = extract_tissue_subgraph(engine, TissueType.LIVER)
   comparison = compare_tissue_metabolism(engine, "As", [TissueType.LIVER, TissueType.LUNG])

This module is also demonstrated in ``examples/population_and_tissue_demo.py``.

Oxidative Stress and Expanded Metals
------------------------------------

The oxidative stress and expanded metal modules extend the baseline heavy metal
coverage with biomarker catalogs, ROS pathways, and additional metals such as
lead, mercury, cobalt, and antimony.

.. code-block:: python

   from MetalloGraph import (
       build_expanded_metal_graph,
       build_os_marker_graph,
       get_all_expanded_metals,
       get_markers_by_metal,
   )

   metals = get_all_expanded_metals()
   cadmium_markers = get_markers_by_metal("Cadmium")
   expanded_graph = build_expanded_metal_graph()
   os_graph = build_os_marker_graph("Cadmium")

See ``examples/oxidative_stress_and_expanded_metals_demo.py`` for a complete
walkthrough.

TK/TD Modeling and Cross-Species Scaling
----------------------------------------

Use :mod:`MetalloGraph.tk_td_modeling` for simplified toxicokinetic and
toxicodynamic calculations, and :mod:`MetalloGraph.cross_species` for allometric
scaling and uncertainty-factor helpers.

Typical use cases include:

- comparing exposure scenarios across routes and durations
- estimating tissue dose metrics from simplified compartment models
- scaling doses or clearance values between species
- deriving reference doses with configurable uncertainty factors

Publication Figures
-------------------

MetalloGraph also includes static figure helpers intended for manuscript or
report generation:

- :mod:`MetalloGraph.figure_architecture`
- :mod:`MetalloGraph.androgen_publication_figure`
- :mod:`MetalloGraph.exemplar_pathways_figure`
- :mod:`MetalloGraph.pharmacogenomic_risk_figure`

These helpers are designed for scripted export in notebooks or batch workflows
and load Matplotlib lazily when rendering is requested.
