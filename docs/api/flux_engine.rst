``MetalloGraph.flux_engine``
============================

Quantitative metabolic flux modeling using genotype modifiers, tissue weights,
and Michaelis-Menten / Hill kinetics.

The flux layer accepts both the core phenotype labels (``PM``, ``IM``, ``NM``,
``RM``, ``UM``) and the cohort-style aliases used by the packaged simulation
modules, including GST copy-number states (``present`` / ``null``),
``CYP2E1`` ``UM_c1c1``, and conservative ``CYP1A1`` ``*2A`` carrier states.

Tissue Weight Sources
---------------------

The packaged flux engine supports two tissue-weighting modes:

- ``curated``: default. Preserves the original ``04_flux_model`` scientific
  calibration and validation behavior by using the curated
  ``kinetic_parameters.json`` tissue weights.
- ``gtex``: optional exploratory mode. Uses quantitative GTEx weights where
  available, then falls back to the curated table for genes or tissues not
  covered by GTEx.

Use ``tissue_weight_source="curated"`` when you need source-parity results or
want to compare directly against the original extension validation cases.

Example
-------

.. code-block:: python

   from MetalloGraph import compute_pathway_flux

   # Source-parity default
   curated = compute_pathway_flux(
       "PAH",
       {"CYP1A1": "NM", "GSTM1": "null"},
       tissue="Lung",
   )

   # Explicit GTEx mode
   gtex = compute_pathway_flux(
       "PAH",
       {"CYP1A1": "NM", "GSTM1": "null"},
       tissue="Lung",
       tissue_weight_source="gtex",
   )

CLI
---

The package also exposes a clean wrapper CLI:

.. code-block:: bash

   python -m MetalloGraph.flux_cli --validate
   python -m MetalloGraph.flux_cli --carcinogen PAH --tissue Lung --genotypes '{"CYP1A1":"NM","GSTM1":"null"}'
   python -m MetalloGraph.flux_cli --sensitivity --gene GSTM1 --carcinogen PAH --tissue Lung
   python -m MetalloGraph.flux_cli --carcinogen PAH --tissue Lung --tissue-weight-source gtex

.. automodule:: MetalloGraph.flux_engine
   :members:
   :undoc-members:
