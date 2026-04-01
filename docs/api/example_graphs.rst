``MetalloGraph.example_graphs``
===============================

Curated showcase builders and manuscript-aligned architecture summaries. The
default full-legends builder returns the 96-node manuscript showcase; pass
``include_heavy_metals=True`` to upgrade it with the bundled module-01
heavy-metal reference layer.

Data Structures
---------------

.. autoclass:: MetalloGraph.example_graphs.ArchitectureInventoryGroup
   :members:

.. autoclass:: MetalloGraph.example_graphs.ArchitectureSummary
   :members:

Showcase Builders
-----------------

.. autofunction:: MetalloGraph.example_graphs.build_androgen_module_graph

.. autofunction:: MetalloGraph.example_graphs.build_androgen_module_engine

.. autofunction:: MetalloGraph.example_graphs.build_full_legends_graph

.. autofunction:: MetalloGraph.example_graphs.build_full_legends_engine

.. autofunction:: MetalloGraph.example_graphs.build_full_legends_architecture_summary

.. autofunction:: MetalloGraph.example_graphs.write_full_legends_exports
