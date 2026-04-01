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

Module-01 Heavy-Metal Reference Graph
-------------------------------------

The original ``01_heavy_metals`` extension is bundled directly in the package
as a native reference graph and merge helper.

.. code-block:: python

   from MetalloGraph import (
       build_full_legends_graph,
       load_heavy_metal_reference_graph,
       merge_heavy_metal_reference_into,
   )

   manuscript_showcase = build_full_legends_graph()
   showcase_with_metals = build_full_legends_graph(include_heavy_metals=True)
   heavy_metal_reference = load_heavy_metal_reference_graph()
   combined = merge_heavy_metal_reference_into(manuscript_showcase)

Use ``build_full_legends_graph()`` when you want the 96-node manuscript-style
showcase, and ``include_heavy_metals=True`` or
``load_heavy_metal_reference_graph()`` when you want the integrated 122-node
reference graph with arsenic, cadmium, chromium(VI), nickel, and beryllium.

Wave 2 Carcinogen Classes
-------------------------

Use :mod:`MetalloGraph.wave2_classes` for the aldehyde, dioxin/AhR,
nitrosamine, and chlorinated-solvent expansion layer.

.. code-block:: python

   from MetalloGraph import build_single_class_graph, build_wave2_class_graph

   standalone_wave2 = build_wave2_class_graph(include_core=False)
   aldehydes_on_core = build_single_class_graph("Aldehydes", include_core=True)

The packaged module restores the full Wave 2 source payload and keeps the
standalone builders self-contained by including only the minimal referenced
core nodes needed for cross-linked pathways. It also aligns the nitrosamine
adduct endpoint to the package's canonical ``O6_methyl_dG`` identifier and
adds an ``Ethanol`` bridge node so the acetaldehyde branch is traversable.

Population Simulation
---------------------

Use :mod:`MetalloGraph.population_simulation` when you need synthetic cohorts,
participant-level risk execution across the quantitative engines, or the
source-compatible All of Us workflow modules for ingestion, batch execution,
phenotype extraction, population analysis, and validation.

.. code-block:: python

   from MetalloGraph import generate_synthetic_cohort, run_population_simulation

   cohort = generate_synthetic_cohort(100, seed=42)
   result = run_population_simulation(participants=cohort, validate=True)

This module complements :mod:`MetalloGraph.population_genomics`:
``population_genomics`` provides static ancestry-aware allele-frequency and
panel utilities, while ``population_simulation`` runs synthetic participants
through the risk pipeline.

Internally, the population-simulation package now uses one canonical source
per concern instead of keeping two independent implementations:

- ``population_simulation._core`` is the canonical typed synthetic API
- ``population_simulation.phenotype_extractor`` is the canonical phenotype catalog
- ``population_simulation.validation_framework`` is the canonical published-OR reference set
- ``allofus_adapter`` and ``phenotype_extractor`` keep source-compatible wrapper helpers for dict-based workflows

That keeps the typed API and the source-style AoU workflow aligned for the same
seeded synthetic data rather than letting them drift apart.

The package surface now includes these source-compatible submodules:

.. code-block:: python

   from MetalloGraph.population_simulation.allofus_adapter import (
       generate_synthetic_cohort as generate_aou_synthetic_cohort,
       get_bigquery_sql,
   )
   from MetalloGraph.population_simulation.batch_runner import PopulationSimulation
   from MetalloGraph.population_simulation.phenotype_extractor import (
       generate_synthetic_cancer_labels,
       get_phenotype_sql,
   )
   from MetalloGraph.population_simulation.population_analysis import generate_population_report
   from MetalloGraph.population_simulation.validation_framework import run_full_validation

   participants = generate_aou_synthetic_cohort(100, seed=42)
   labels = generate_synthetic_cancer_labels(participants, seed=42)

Use ``python -m MetalloGraph.population_simulation.batch_runner`` and the
corresponding ``python -m MetalloGraph.population_simulation.<module>`` entry
points instead of running standalone files from the removed extension folder.

Unified Patient API
-------------------

Use :mod:`MetalloGraph.unified_api` when you want one typed patient-level entry
across tissue weighting, flux modeling, exposure integration, and
multi-carcinogen interaction analysis, or when you want to enrich a
``KnowledgeGraph`` with package-native quantitative annotations.

.. code-block:: python

   from MetalloGraph import enrich_knowledge_graph, patient_risk_query

   profile = patient_risk_query(
       {"GSTM1": "null", "ALDH2": "*1/*2", "CYP1A1": "UM"},
       tissue="Lung",
       lifestyle={"smoking": True, "alcohol_heavy": True},
   )
   enriched_graph = enrich_knowledge_graph(graph)

The unified API is designed for application code and scripted assessments that
need one result object with explicit pipeline warnings and partial-failure
reporting, while the lower-level engines remain available for targeted use.

Tissue-Specific Subgraphs
-------------------------

Use :mod:`MetalloGraph.tissue_subgraphs` to focus a graph on tissue-relevant
enzymes, restore the original ``03_tissue_views`` report/filter workflow, and
compare tissue-specific pathway capacity.

.. code-block:: python

   from MetalloGraph import (
       TissueType,
       annotate_graph_with_tissue_weights,
       compare_tissue_metabolism,
       extract_tissue_subgraph,
       filter_graph_by_tissue,
       generate_tissue_report,
   )

   liver_view = extract_tissue_subgraph(engine, TissueType.LIVER)
   comparison = compare_tissue_metabolism(engine, "As", [TissueType.LIVER, TissueType.LUNG])
   report = generate_tissue_report("Lung")
   map_ready_graph = annotate_graph_with_tissue_weights(graph)
   filtered_json = filter_graph_by_tissue(raw_graph_dict, "Kidney", threshold=0.05)

The bundled D3 reference map now ships with GTEx ``tissue_weights`` on its
enzyme nodes, so the checked-in viewer can filter the reference graph by
tissue directly.

This module is also demonstrated in ``examples/population_and_tissue_demo.py``
and can be invoked from the shell with ``python -m MetalloGraph.tissue_subgraphs``.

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

Quantitative Risk Engines
-------------------------

MetalloGraph also ships a quantitative risk stack built from carcinogen-class
expansion, tissue weighting, kinetic flux modeling, exposure integration, and
multi-carcinogen interaction analysis.

.. code-block:: python

   from MetalloGraph import (
       JHBUI10030_GENOTYPES,
       JHBUI10030_PROFILE_A,
       JHBUI10030_PROFILE_B,
       compute_exposure_weighted_risk,
       compute_interaction_matrix,
       compute_pathway_flux,
       enzyme_induction_modifier,
       format_comparison_table,
       full_profile_comparison,
       get_exposure_scenarios,
       run_exposure_validation_cases,
   )

   flux = compute_pathway_flux(
       "PAH",
       {"GSTM1": "null"},
       tissue="Lung",
       tissue_weight_source="curated",
   )
   scenarios = get_exposure_scenarios("PAH")
   risk = compute_exposure_weighted_risk(
       "PAH",
       {"GSTM1": "null"},
       "Lung",
       exposure_scenario="smoker",
   )
   comparison = full_profile_comparison(
       JHBUI10030_GENOTYPES,
       "Liver",
       JHBUI10030_PROFILE_A,
       JHBUI10030_PROFILE_B,
       profile_a_name="Profile_A",
       profile_b_name="Profile_B",
   )
   table = format_comparison_table(comparison)
   run_exposure_validation_cases()
   induction = enzyme_induction_modifier({"smoking": True, "alcohol_heavy": True})
   interactions = compute_interaction_matrix(
       {"PAH": 3.0, "benzene": 6.0, "ethanol": 8.0},
       genotypes={"GSTM1": "null", "CYP2E1": "NM"},
       tissue="Liver",
       lifestyle={"smoking": True, "alcohol_heavy": True},
   )

The flux layer defaults to the curated source-parity tissue weights used in the
original ``04_flux_model`` validation set. Pass
``tissue_weight_source="gtex"`` only when you explicitly want quantitative
GTEx weighting instead of the validated curated table.

The module also supports a source-style CLI via
``python -m MetalloGraph.flux_cli --validate`` and
``python -m MetalloGraph.flux_cli --sensitivity ...``.

The exposure layer now mirrors the original ``05_exposure`` operational
workflow as well. Use ``python -m MetalloGraph.exposure_cli --validate`` for
the built-in four-case reference report, ``--list-scenarios`` to inspect
curated exposure profiles, or ``--patient JHBUI-10030 --full-comparison`` to
run the packaged preset comparison used in the source validation set.

The interaction layer now mirrors the original ``06_interactions`` workflow
too. Use ``python -m MetalloGraph.interaction_cli --validate`` for the full
four-case interaction validation suite, ``--list-profiles`` to inspect the
bundled ``EXPOSURE_PROFILES`` catalog, or ``--critical-interactions`` to print
genotype-specific high-risk interaction warnings from the command line.

This engine stack is intended for scripted analysis rather than the interactive
graph builders, and each layer can be used independently.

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
