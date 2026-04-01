``MetalloGraph.exposure_engine``
================================

Exposure-weighted risk scoring across curated carcinogen scenarios, including
questionnaire-driven scenario mapping and lifetime risk helpers.

The packaged module now preserves both layers of the original
``05_exposure`` extension:

- typed dataclass results for application code
- source-compatible helpers such as ``get_database()``,
  ``format_results_table()``, ``format_comparison_table()``,
  ``JHBUI10030_*`` presets, and ``run_exposure_validation_cases()``

CLI usage:

.. code-block:: bash

   python -m MetalloGraph.exposure_cli --validate
   python -m MetalloGraph.exposure_cli --list-scenarios PAH
   python -m MetalloGraph.exposure_cli --patient JHBUI-10030 --full-comparison

.. automodule:: MetalloGraph.exposure_engine
   :members:
   :undoc-members:
