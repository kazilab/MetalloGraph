``MetalloGraph.interaction_engine``
===================================

Multi-carcinogen interaction modeling for enzyme competition, glutathione
depletion, and lifestyle-driven induction effects.

The packaged module now includes the full operational layer from the original
``06_interactions`` extension:

- bundled ``EXPOSURE_PROFILES`` such as ``smoker_heavy_drinker`` and ``JHBUI_10030``
- four built-in validation case runners
- ``run_interaction_validation_cases()`` for the full suite
- a CLI wrapper at ``python -m MetalloGraph.interaction_cli``

CLI usage:

.. code-block:: bash

   python -m MetalloGraph.interaction_cli --validate
   python -m MetalloGraph.interaction_cli --list-profiles
   python -m MetalloGraph.interaction_cli --profile smoker_heavy_drinker --genotypes '{"GSTM1":"null","CYP2E1":"NM"}' --tissue Liver
   python -m MetalloGraph.interaction_cli --critical-interactions --genotypes '{"GSTM1":"null","NQO1":"homozygous_609TT"}'

.. automodule:: MetalloGraph.interaction_engine
   :members:
   :undoc-members:
