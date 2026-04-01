``MetalloGraph.tissue_subgraphs``
=================================

Helpers for extracting tissue-specific pathway views and comparing tissue
metabolism capacity across graph contexts.

This module now covers both the package-native graph workflow and the original
``03_tissue_views`` compatibility layer:

- GTEx-backed helpers such as ``get_tissue_weights()`` and
  ``generate_tissue_report()``
- source-compatible raw JSON filtering via ``filter_graph_by_tissue()``
- carcinogen-class rankings via ``get_top_carcinogen_classes_for_tissue()``
- graph annotation via ``annotate_graph_with_tissue_weights()`` so exported
  D3 reference maps can expose tissue-aware controls

Example
-------

.. code-block:: python

   from MetalloGraph import (
       annotate_graph_with_tissue_weights,
       build_full_legends_graph,
       filter_graph_by_tissue,
       generate_tissue_report,
   )

   graph = build_full_legends_graph(include_heavy_metals=True)
   enriched = annotate_graph_with_tissue_weights(graph)
   report = generate_tissue_report("Lung")

   raw_slice = filter_graph_by_tissue(
       {"nodes": [...], "edges": [...]},
       "Liver",
       threshold=0.05,
   )

CLI
---

The module can also be used directly from the command line:

.. code-block:: bash

   python -m MetalloGraph.tissue_subgraphs --list-tissues
   python -m MetalloGraph.tissue_subgraphs --report Prostate
   python -m MetalloGraph.tissue_subgraphs --weights-only Lung
   python -m MetalloGraph.tissue_subgraphs --tissue Liver --input graph.json --output liver_graph.json

.. automodule:: MetalloGraph.tissue_subgraphs
   :members:
   :undoc-members:
