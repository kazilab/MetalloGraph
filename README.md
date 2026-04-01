# MetalloGraph

[![CI](https://github.com/kazilab/MetalloGraph/actions/workflows/ci.yml/badge.svg)](https://github.com/kazilab/MetalloGraph/actions/workflows/ci.yml)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

Build, curate, analyze, and export heavy metal carcinogen metabolism knowledge graphs.

MetalloGraph maps the metabolism, DNA damage, repair pathways, and susceptibility modifiers associated with IARC heavy metal carcinogens, with a core focus on arsenic, cadmium, chromium(VI), nickel, and beryllium. The package also includes scientific extension modules for expanded metal coverage, oxidative stress biomarkers, population-aware pharmacogenomics, tissue-specific pathway views, toxicokinetic/toxicodynamic modeling, and cross-species extrapolation.

Part of the CarcinoGenomic Platform, a multi-layer pipeline for individualized carcinogen metabolism risk assessment from germline DNA.

Release metadata is sourced from `MetalloGraph/_version.py`, and runtime
branding metadata is sourced from `MetalloGraph/branding.py`.

## Acknowledgement

Parts of this documentation and code were created with assistance from ChatGPT Codex and Claude Code.

## What Ships in the Repo

MetalloGraph includes:

- A manuscript-style showcase graph with **96 nodes** and **102 edges**
- A bundled heavy-metal reference graph with **122 nodes** and **144 edges**
- LLM-assisted extraction with pluggable OpenAI and Ollama backends
- Mode-aware ingestion with `exploratory` and `strict` validation behavior
- Visibility-aware export with `all`, `validated_only`, and `exploratory_only`
- Streamlit and Dash viewers for interactive graph exploration
- SQLite-backed local revision storage
- Scientific extensions for oxidative stress, expanded metals, population genomics, tissue subgraphs, TK/TD modeling, and cross-species scaling
- Publication-style figure helpers for architecture, exemplar pathways, androgen pathways, and pharmacogenomic risk summaries

## Installation

For local development or documentation work, install from source:

```bash
pip install -e .
```

Optional extras:

| Group | Install | Provides |
|---|---|---|
| `llm` | `pip install -e ".[llm]"` | OpenAI backend support |
| `ollama` | `pip install -e ".[ollama]"` | Ollama backend support |
| `db` | `pip install -e ".[db]"` | KEGG and CTD HTTP lookups |
| `streamlit` | `pip install -e ".[streamlit]"` | Streamlit app and AGraph preview |
| `viewer` | `pip install -e ".[viewer]"` | Dash Cytoscape viewer |
| `notebook` | `pip install -e ".[notebook]"` | Jupyter, Plotly, Matplotlib |
| `dev` | `pip install -e ".[dev]"` | pytest, ruff, mypy |
| `docs` | `pip install -e ".[docs]"` | Sphinx, MyST, Furo |
| `all` | `pip install -e ".[all]"` | All optional features |

## Start Here

Choose the shortest path that matches what you need:

| Goal | Start with | Next step |
|---|---|---|
| Browse the bundled reference graph | `build_full_legends_graph()` | add `include_heavy_metals=True` when you want the full 122-node bundled graph |
| Launch the interactive app | `pip install -e ".[streamlit]"` | `streamlit run MetalloGraph/app.py` |
| Run one patient-level quantitative risk query | `patient_risk_query()` | see the Scientific Extension Modules section below |
| Run population-scale simulation or validation | `MetalloGraph.population_simulation` | start with `batch_runner` or `run_population_simulation()` |
| Build the docs locally | `pip install -e ".[docs]"` | `sphinx-build -b html docs docs/_build/html` |

## Quick Start

### Run the Bundled Examples

No API key is required for the bundled example scripts.

```bash
python examples/build_bap_graph.py
python examples/mode_visibility_demo.py
python examples/population_and_tissue_demo.py
python examples/oxidative_stress_and_expanded_metals_demo.py
```

These cover:

- loading and exporting a bundled benzo[a]pyrene graph
- strict vs exploratory merge behavior and visibility-aware exports
- population pharmacogenomics and tissue-specific pathway extraction
- oxidative stress biomarkers and expanded metal profiles

### Use the Library Directly

Install `MetalloGraph[llm]` for the OpenAI backend or `MetalloGraph[ollama]`
for the Ollama backend before using `extract_graph`.

```python
from MetalloGraph import (
    GraphEngine,
    GraphMode,
    GraphVisibility,
    centrality,
    extract_graph,
    to_json,
)

kg = extract_graph(
    "Arsenic is methylated by AS3MT to MMA(III), which contributes to oxidative DNA damage.",
    mode=GraphMode.EXPLORATORY,
)

engine = GraphEngine()
engine.merge(kg, mode=GraphMode.EXPLORATORY)

scores = centrality(engine, method="degree")
to_json(engine, "graph_validated.json", visibility=GraphVisibility.VALIDATED_ONLY)
```

### Load the Heavy-Metal Reference Graph

```python
from MetalloGraph import (
    build_full_legends_graph,
    load_heavy_metal_reference_graph,
    merge_heavy_metal_reference_into,
)

# 96-node manuscript showcase
showcase = build_full_legends_graph()

# 122-node showcase with the bundled module-01 heavy-metal layer
showcase_with_metals = build_full_legends_graph(include_heavy_metals=True)

# Direct access to the bundled heavy-metal reference graph
heavy_metal_reference = load_heavy_metal_reference_graph()

# Old add_heavy_metals.py-style merge workflow, but with package-native models
combined = merge_heavy_metal_reference_into(showcase)
```

### Run the Streamlit App

```bash
pip install -e ".[streamlit]"
streamlit run MetalloGraph/app.py
```

App mode defaults to `stateless`. To enable local revision history:

```bash
export MetalloGraph_MODE=local
streamlit run MetalloGraph/app.py
```

If you want LLM extraction in the UI, set an API key:

```bash
export OPENAI_API_KEY="sk-..."
```

### Launch the Dash Viewer

```bash
pip install -e ".[viewer]"
```

```python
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
```

## Scientific Extension Modules

MetalloGraph extends beyond the core reference graph:

- `MetalloGraph.wave2_classes` restores the full Wave 2 aldehyde, dioxin/AhR, nitrosamine, and chlorinated-solvent payload with self-contained standalone graphs and class-scoped core merges
- `MetalloGraph.flux_engine` computes genotype- and tissue-adjusted activation/detoxification flux profiles, with curated source-parity weights by default and optional GTEx weighting
- `MetalloGraph.exposure_engine` turns curated exposure scenarios into exposure-weighted risk summaries
- `MetalloGraph.interaction_engine` models multi-carcinogen enzyme competition, GSH depletion, and induction effects
- `MetalloGraph.population_genomics` provides allele-frequency lookups, population risk profiles, and population-aware panel builders
- `MetalloGraph.population_simulation` is now a real package: it keeps the typed synthetic-cohort API and also ships the source-compatible `allofus_adapter`, `phenotype_extractor`, `batch_runner`, `population_analysis`, and `validation_framework` modules
- `MetalloGraph.unified_api` provides one typed patient-level risk query and graph enrichment helpers across tissue, flux, exposure, and interaction layers
- `MetalloGraph.tissue_subgraphs` extracts tissue-focused pathway slices, restores the `03_tissue_views` report/filter helpers, and annotates graphs for tissue-aware reference-map exports
- `MetalloGraph.oxidative_stress` models ROS pathways, oxidative stress biomarkers, and biomarker-based risk summaries
- `MetalloGraph.expanded_metals` adds heavy-metal reference graph loaders, merge helpers, and lead/mercury/cobalt/antimony profiles with IARC classifications and co-exposure helpers
- `MetalloGraph.tk_td_modeling` provides simplified TK/TD scenario modeling and dose metrics
- `MetalloGraph.cross_species` provides allometric scaling and uncertainty-factor helpers for extrapolation
- `MetalloGraph.figure_architecture` and related figure modules generate publication-style summaries

### Population Simulation

```python
from MetalloGraph import (
    generate_synthetic_cohort,
    generate_synthetic_cancer_labels,
    run_population_simulation,
)
from MetalloGraph.population_simulation.batch_runner import PopulationSimulation
from MetalloGraph.population_simulation.validation_framework import run_full_validation
```

`MetalloGraph.population_simulation` now has one canonical internal layout:
the typed synthetic API lives in `population_simulation._core`, the richer
phenotype catalog comes from `population_simulation.phenotype_extractor`, and
the published epidemiology references come from
`population_simulation.validation_framework`. The source-compatible AoU-facing
helpers remain available, but they now wrap those canonical package sources
instead of maintaining a second independent implementation.

That means these pairs stay aligned by design:

- `MetalloGraph.generate_synthetic_cohort()` and `MetalloGraph.population_simulation.allofus_adapter.generate_synthetic_cohort()`
- `MetalloGraph.generate_synthetic_cancer_labels()` and `MetalloGraph.population_simulation.phenotype_extractor.generate_synthetic_cancer_labels()`

Use the top-level functions when you want typed dataclasses in application
code, and use the submodules when you need source-compatible dict/JSONL/CLI
workflow pieces such as BigQuery SQL templates, checkpointed batch runs, and
disk-backed validation reports.

### Wave 2 Builders

```python
from MetalloGraph import build_single_class_graph, build_wave2_class_graph

standalone_wave2 = build_wave2_class_graph(include_core=False)
aldehydes_on_core = build_single_class_graph("Aldehydes", include_core=True)
```

The packaged Wave 2 module preserves the original 34-node / 43-edge scientific
payload, aligns the nitrosamine adduct endpoint to the core
`O6_methyl_dG` identifier, and adds a small `Ethanol` bridge node so the
aldehyde branch resolves cleanly inside MetalloGraph.

### Flux Modeling

```python
from MetalloGraph import compute_pathway_flux

# Default: original 04_flux_model calibrated tissue weights
curated = compute_pathway_flux(
    "PAH",
    {"CYP1A1": "NM", "GSTM1": "null"},
    tissue="Lung",
)

# Optional exploratory mode: GTEx quantitative tissue weights
gtex = compute_pathway_flux(
    "PAH",
    {"CYP1A1": "NM", "GSTM1": "null"},
    tissue="Lung",
    tissue_weight_source="gtex",
)
```

The default `tissue_weight_source="curated"` preserves the original
`04_flux_model` validation behavior, because the kinetic model and published
comparison cases were calibrated against the curated tissue weights in
`kinetic_parameters.json`. GTEx weighting remains available as an explicit
opt-in mode for exploratory analysis.

You can also run the restored source-style CLI:

```bash
python -m MetalloGraph.flux_cli --validate
python -m MetalloGraph.flux_cli --carcinogen PAH --tissue Lung --genotypes '{"CYP1A1":"NM","GSTM1":"null"}'
python -m MetalloGraph.flux_cli --sensitivity --gene GSTM1 --carcinogen PAH --tissue Lung
```

### Exposure Integration

```python
from MetalloGraph import (
    JHBUI10030_GENOTYPES,
    JHBUI10030_PROFILE_A,
    JHBUI10030_PROFILE_B,
    compute_exposure_weighted_risk,
    format_comparison_table,
    full_profile_comparison,
    get_database,
    run_exposure_validation_cases,
)

db = get_database()

result = compute_exposure_weighted_risk(
    "PAH",
    {"GSTM1": "null", "CYP1A1": "*1/*1"},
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

print(format_comparison_table(comparison))
run_exposure_validation_cases()
```

The packaged exposure engine now preserves the original `05_exposure` workflow
as well as the newer typed API. It includes:

- source-compatible `get_database()`, `format_results_table()`, and `format_comparison_table()` helpers
- bundled `JHBUI10030_GENOTYPES`, `JHBUI10030_PROFILE_A`, and `JHBUI10030_PROFILE_B` presets
- a built-in exposure validation runner matching the original four reference cases
- a dedicated CLI wrapper for scenario listing, LECR calculations, patient-profile comparison, and validation

```bash
python -m MetalloGraph.exposure_cli --validate
python -m MetalloGraph.exposure_cli --list-scenarios PAH
python -m MetalloGraph.exposure_cli --genotypes '{"ALDH2":"*1/*2"}' --tissue Liver --class Aldehyde --scenario moderate_drinker
python -m MetalloGraph.exposure_cli --patient JHBUI-10030 --full-comparison
```

### Multi-Carcinogen Interactions

```python
from MetalloGraph import (
    EXPOSURE_PROFILES,
    compute_interaction_matrix,
    identify_critical_interactions,
    run_interaction_validation_cases,
)

profile = EXPOSURE_PROFILES["smoker_heavy_drinker"]
result = compute_interaction_matrix(
    profile["exposure"],
    genotypes={"GSTM1": "null", "CYP2E1": "NM"},
    tissue="Liver",
    lifestyle=profile["lifestyle"],
)

warnings = identify_critical_interactions({"GSTM1": "null", "NQO1": "homozygous_609TT"})
run_interaction_validation_cases()
```

The interaction engine now preserves the original `06_interactions` operational
workflow while keeping the package-native typed results. It includes:

- bundled `EXPOSURE_PROFILES` for smoker, heavy-drinker, industrial, and `JHBUI_10030` scenarios
- restored validation runners for all four source reference cases
- corrected source-parity GSH handling for `GSTM1=null` mixed-exposure profiles
- a dedicated CLI wrapper for validation, profile execution, critical-interaction listing, and JSON export

```bash
python -m MetalloGraph.interaction_cli --validate
python -m MetalloGraph.interaction_cli --list-profiles
python -m MetalloGraph.interaction_cli --profile smoker_heavy_drinker --genotypes '{"GSTM1":"null","CYP2E1":"NM"}' --tissue Liver
python -m MetalloGraph.interaction_cli --critical-interactions --genotypes '{"GSTM1":"null","NQO1":"homozygous_609TT"}'
```

### Tissue Views and the Reference Map

```python
from MetalloGraph import (
    GraphEngine,
    annotate_graph_with_tissue_weights,
    build_full_legends_graph,
    filter_graph_by_tissue,
    generate_tissue_report,
    to_graph_data_js,
)

report = generate_tissue_report("Lung")

raw_graph_slice = filter_graph_by_tissue(
    {"nodes": [...], "edges": [...]},
    "Kidney",
    threshold=0.05,
)

reference_graph = annotate_graph_with_tissue_weights(
    build_full_legends_graph(include_heavy_metals=True)
)
engine = GraphEngine()
engine.load(reference_graph)
to_graph_data_js(engine, "exports/graph-data.js")
```

The checked-in D3 reference map in `MetalloGraph/map/graph-data.js` now ships
with GTEx `tissue_weights` on enzyme nodes, and the bundled viewer adds a
tissue selector plus threshold slider for inspecting tissue-specific pathway
context directly from the reference graph.

## Project Structure

```text
MetalloGraph/
├── pyproject.toml
├── requirements.txt
├── README.md
├── CHANGELOG.md
├── CONTRIBUTING.md
├── CODE_OF_CONDUCT.md
├── MetalloGraph/
│   ├── __init__.py
│   ├── _version.py
│   ├── branding.py
│   ├── app.py
│   ├── config.py
│   ├── engine.py
│   ├── exporter.py
│   ├── example_graphs.py
│   ├── unified_api.py
│   ├── wave2_classes.py
│   ├── flux_engine.py
│   ├── exposure_engine.py
│   ├── interaction_engine.py
│   ├── tissue_subgraphs.py
│   ├── expanded_metals.py
│   ├── oxidative_stress.py
│   ├── population_genomics.py
│   ├── population_simulation/
│   ├── db_clients/
│   ├── data/
│   ├── map/
│   ├── reference_graphs/
│   ├── temp_kg/
│   └── ui_*.py
├── docs/
│   ├── conf.py
│   ├── quickstart.rst
│   ├── scientific-extensions.rst
│   ├── changelog.md
│   └── api/
├── examples/
│   ├── build_bap_graph.py
│   ├── mode_visibility_demo.py
│   ├── population_and_tissue_demo.py
│   └── oxidative_stress_and_expanded_metals_demo.py
└── tests/
```

This is an overview, not an exhaustive file listing. Generated content such as
`docs/_build/` is intentionally omitted.

## Documentation

Build the Sphinx docs locally with:

```bash
pip install -e ".[docs]"
sphinx-build -b html docs docs/_build/html
```

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for the development workflow, expected
verification steps, and guidance on where new scientific-extension work should
live. Repository conduct expectations are in [CODE_OF_CONDUCT.md](CODE_OF_CONDUCT.md).

## Development

```bash
pip install -e ".[all]"
pytest
ruff check .
mypy MetalloGraph/
```

## License

MIT
