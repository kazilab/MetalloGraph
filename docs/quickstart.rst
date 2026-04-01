Quick Start
===========

Installation
------------

For local development, examples, and docs work, install from source:

.. code-block:: bash

   pip install -e .

Optional dependency groups:

- ``llm`` — OpenAI backend support
- ``ollama`` — Ollama local backend support
- ``db`` — KEGG and CTD lookups
- ``streamlit`` — Streamlit UI and agraph visualization
- ``viewer`` — Dash Cytoscape advanced graph viewer
- ``notebook`` — Jupyter, Plotly, and Matplotlib
- ``dev`` — pytest, ruff, mypy
- ``docs`` — Sphinx, MyST, and Furo for documentation builds
- ``all`` — everything above

Choose a Starting Point
-----------------------

Use the shortest path that matches your task:

- Browse the bundled reference graph: jump to `Loading Bundled Heavy-Metal Reference Graphs`_
- Launch the interactive app: jump to `Streamlit App`_
- Run the quantitative risk modules: jump to :doc:`scientific-extensions`
- Build the docs locally: jump to `Documentation Build`_

Bundled Examples
----------------

All bundled example scripts can be run without an API key:

.. code-block:: bash

   python examples/build_bap_graph.py
   python examples/mode_visibility_demo.py
   python examples/population_and_tissue_demo.py
   python examples/oxidative_stress_and_expanded_metals_demo.py

These scripts demonstrate:

- loading a bundled benzo[a]pyrene example graph and exporting HTML and JSON
- exploratory vs strict merge behavior together with visibility-aware export
- population-aware pharmacogenomics and tissue-specific pathway extraction
- oxidative stress biomarkers and expanded heavy metal coverage

Streamlit App
-------------

.. code-block:: bash

   pip install -e ".[streamlit]"
   streamlit run MetalloGraph/app.py

App mode defaults to ``stateless``. To set it explicitly:

.. code-block:: bash

   export MetalloGraph_MODE=stateless

Set your OpenAI API key in the sidebar, or via environment variable:

.. code-block:: bash

   export OPENAI_API_KEY="sk-..."

For local persistence and revision history, switch to local mode:

.. code-block:: bash

   export MetalloGraph_MODE=local
   streamlit run MetalloGraph/app.py

Jupyter
-------

.. code-block:: bash

   pip install -e ".[notebook]"
   jupyter lab

No notebook file is currently bundled in the repository. Use the installed
package from your own notebook, or start from the runnable examples in
``examples/``.

Advanced Viewer
---------------

.. code-block:: bash

   pip install -e ".[viewer]"

.. code-block:: python

   from MetalloGraph import (
       GraphVisibility,
       ViewerLayoutMode,
       launch_dash_viewer,
       write_cytoscape_bundle,
   )

   write_cytoscape_bundle(
       engine,
       "exports/graph_cytoscape.json",
       visibility=GraphVisibility.ALL,
       layout_mode=ViewerLayoutMode.COSE,
   )

   launch_dash_viewer(
       engine,
       visibility=GraphVisibility.ALL,
       layout_mode=ViewerLayoutMode.COSE,
       port=8050,
   )

Python Library
--------------

For LLM extraction, install either ``MetalloGraph[llm]`` or
``MetalloGraph[ollama]`` first.

.. code-block:: python

   from MetalloGraph import (
       GraphEngine,
       GraphMode,
       GraphVisibility,
       centrality,
       extract_graph,
       to_json,
   )

   # LLM-powered extraction
   # exploratory keeps provisional nodes and edges
   kg = extract_graph(
       "Arsenic is methylated by AS3MT to MMA(III), the most toxic metabolite...",
       mode=GraphMode.EXPLORATORY,
   )
   engine = GraphEngine()
   engine.merge(kg, mode=GraphMode.EXPLORATORY)

   print(engine.node_count, "nodes")
   print(centrality(engine, method="degree"))
   to_json(engine, "validated_only.json", visibility=GraphVisibility.VALIDATED_ONLY)

Graph Modes
^^^^^^^^^^^

MetalloGraph uses two ingestion modes:

- ``exploratory`` keeps unmatched and custom content, annotated as provisional
- ``strict`` keeps only canonically grounded nodes and edges

.. code-block:: python

   from MetalloGraph import GraphEngine, GraphMode, extract_graph

   strict_kg = extract_graph(
       "Chromium(VI) is reduced to Cr(III) forming binary Cr-DNA adducts",
       mode=GraphMode.STRICT,
   )

   engine = GraphEngine()
   warnings = engine.merge(strict_kg, mode=GraphMode.STRICT)
   print(warnings)

Loading Reference Gene Panels
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   from MetalloGraph import (
       GraphEngine,
       build_full_panel,
       get_activity_score_references,
       get_activity_scores,
   )

   # Load all 36 Tier 1 + Tier 2 genes
   kg = build_full_panel()
   engine = GraphEngine()
   engine.load(kg)

   # Look up activity scores for a gene
   scores = get_activity_scores("CYP2D6")
   for s in scores:
       print(f"  {s['allele']}: {s['value']} — {s['phenotype']}")

   refs = get_activity_score_references("CYP2D6")
   for ref in refs or []:
       print(f"  {ref['source_db']}: {ref.get('pmid') or ref.get('record_id')}")

Loading Bundled Heavy-Metal Reference Graphs
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: python

   from MetalloGraph import (
       build_full_legends_graph,
       load_heavy_metal_reference_graph,
       merge_heavy_metal_reference_into,
   )

   # 96-node manuscript showcase
   showcase = build_full_legends_graph()

   # 122-node showcase including the bundled module-01 heavy-metal layer
   showcase_with_metals = build_full_legends_graph(include_heavy_metals=True)

   # Direct access to the bundled heavy-metal reference graph
   heavy_metal_reference = load_heavy_metal_reference_graph()

   # Merge heavy metals into an arbitrary graph
   combined = merge_heavy_metal_reference_into(showcase)

Exporting
^^^^^^^^^

.. code-block:: python

   from MetalloGraph import (
       GraphVisibility,
       ViewerLayoutMode,
       to_gexf,
       to_graph_data_js,
       to_interactive_html,
       to_json,
       to_plotly_html,
       write_cytoscape_bundle,
   )

   # Standalone parseable app HTML
   to_interactive_html(
       engine,
       "exports/graph.html",
       visibility=GraphVisibility.ALL,
   )

   # Standalone Plotly HTML
   to_plotly_html(
       engine,
       "exports/graph_plotly.html",
       visibility=GraphVisibility.ALL,
   )

   # Validated-only HTML
   to_interactive_html(
       engine,
       "exports/graph_validated.html",
       visibility=GraphVisibility.VALIDATED_ONLY,
   )

   # Cytoscape-ready JSON bundle
   write_cytoscape_bundle(
       engine,
       "exports/graph_cytoscape.json",
       visibility=GraphVisibility.ALL,
       layout_mode=ViewerLayoutMode.COSE,
   )

   # D3.js viewer format
   to_graph_data_js(
       engine,
       "exports/graph-data.js",
       visibility=GraphVisibility.ALL,
   )

If you want the D3 viewer bundle to expose GTEx-aware tissue controls, annotate
the graph before exporting:

.. code-block:: python

   from MetalloGraph import GraphEngine, annotate_graph_with_tissue_weights

   tissue_ready = annotate_graph_with_tissue_weights(engine)
   tissue_engine = GraphEngine()
   tissue_engine.load(tissue_ready)
   to_graph_data_js(tissue_engine, "exports/graph-data.js")

   # Plain JSON
   to_json(
       engine,
       "output.json",
       visibility=GraphVisibility.EXPLORATORY_ONLY,
   )

   # GEXF (Gephi)
   to_gexf(
       engine,
       "output.gexf",
       visibility=GraphVisibility.VALIDATED_ONLY,
   )

Scientific Extensions
^^^^^^^^^^^^^^^^^^^^^

MetalloGraph also ships with domain-specific modules beyond the core graph
engine:

- ``MetalloGraph.population_genomics`` for allele frequencies and population risk profiles
- ``MetalloGraph.tissue_subgraphs`` for tissue-aware extraction, GTEx reports, and tissue-filtered D3 exports
- ``MetalloGraph.oxidative_stress`` for ROS pathways and biomarker risk summaries
- ``MetalloGraph.expanded_metals`` for lead, mercury, cobalt, and antimony profiles
- ``MetalloGraph.tk_td_modeling`` for simplified exposure and response modeling
- ``MetalloGraph.cross_species`` for scaling and uncertainty-factor helpers

See :doc:`scientific-extensions` for example calls and module overview.

Filtered Revisions
^^^^^^^^^^^^^^^^^^

In ``local`` app mode, SQLite revision saves can persist either the full graph
or the current visibility slice.

.. code-block:: python

   from MetalloGraph import GraphRepository, GraphVisibility

   with GraphRepository("data/MetalloGraph.sqlite3") as repo:
       repo.save_engine(
           graph_key="bap_demo",
           graph_name="BaP Demo",
           engine=engine,
           visibility=GraphVisibility.VALIDATED_ONLY,
           note="Validated subset only",
       )

See also ``examples/mode_visibility_demo.py`` for a runnable no-API-key
example that demonstrates strict vs exploratory merge behavior and
visibility-aware export.

Documentation Build
-------------------

.. code-block:: bash

   pip install -e ".[docs]"
   sphinx-build -b html docs docs/_build/html
