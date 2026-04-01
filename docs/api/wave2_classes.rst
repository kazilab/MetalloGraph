``MetalloGraph.wave2_classes``
==============================

Wave 2 carcinogen-class expansion covering aldehydes, dioxin/AhR signaling,
nitrosamines, and chlorinated solvents.

The packaged implementation restores the full Wave 2 source payload
(``34`` curated nodes, ``43`` edges), normalizes the NDMA adduct endpoint to
the package's canonical ``O6_methyl_dG`` node ID, and adds a package bridge
node for ``Ethanol`` so aldehyde graphs resolve without dangling edges.

Standalone builders include the minimal core reference nodes needed for
cross-linked pathways such as ``CYP2E1``, ``CYP2A6``, ``MGMT``, ``GSTT1``,
``CYP1A1``, and ``CYP1B1``. ``build_single_class_graph(..., include_core=True)``
merges only the requested class into the core reference graph.

.. automodule:: MetalloGraph.wave2_classes
   :members:
   :undoc-members:
