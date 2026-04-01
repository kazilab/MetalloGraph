``MetalloGraph.population_simulation``
======================================

Package-native population simulation surface.

This package keeps the typed synthetic cohort API and also exposes the
source-compatible All of Us support modules that previously lived in
``07_population_simulation``.

Canonical Layout
----------------

The package now uses one canonical internal source per concern:

- ``MetalloGraph.population_simulation._core`` defines the typed synthetic
  dataclasses and the top-level helper API exported from ``MetalloGraph``.
- ``MetalloGraph.population_simulation.phenotype_extractor`` owns the richer
  cancer phenotype catalog, including SNOMED mappings and ``any_cancer``.
- ``MetalloGraph.population_simulation.validation_framework`` owns the
  published epidemiology reference set used for OR comparison and full
  validation reports.
- ``MetalloGraph.population_simulation.allofus_adapter`` and
  ``MetalloGraph.population_simulation.phenotype_extractor`` keep the
  source-compatible dict-based wrappers used by AoU-style batch workflows.

In practice this means the wrapper-style functions are compatibility layers
over the canonical package logic rather than separate implementations.

Entry Points
------------

Use the top-level package exports for typed application code:

.. code-block:: python

   from MetalloGraph import (
       generate_synthetic_cohort,
       generate_synthetic_cancer_labels,
       run_population_simulation,
   )

Use the submodules when you need the original operational workflow:

.. code-block:: python

   from MetalloGraph.population_simulation.batch_runner import PopulationSimulation
   from MetalloGraph.population_simulation.population_analysis import generate_population_report
   from MetalloGraph.population_simulation.validation_framework import run_full_validation

Run the source-compatible CLIs as package modules:

.. code-block:: bash

   python -m MetalloGraph.population_simulation.allofus_adapter --show-sql smoking_status
   python -m MetalloGraph.population_simulation.batch_runner --synthetic 100 --workers 1
   python -m MetalloGraph.population_simulation.validation_framework --list-references

.. automodule:: MetalloGraph.population_simulation
   :members:
   :undoc-members:

``allofus_adapter``
-------------------

.. automodule:: MetalloGraph.population_simulation.allofus_adapter
   :members:
   :undoc-members:

``phenotype_extractor``
-----------------------

.. automodule:: MetalloGraph.population_simulation.phenotype_extractor
   :members:
   :undoc-members:

``batch_runner``
----------------

.. automodule:: MetalloGraph.population_simulation.batch_runner
   :members:
   :undoc-members:

``population_analysis``
-----------------------

.. automodule:: MetalloGraph.population_simulation.population_analysis
   :members:
   :undoc-members:

``validation_framework``
------------------------

.. automodule:: MetalloGraph.population_simulation.validation_framework
   :members:
   :undoc-members:
