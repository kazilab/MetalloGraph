# MetalloGraph

[![CI](https://github.com/kazilab/MetalloGraph/actions/workflows/ci.yml/badge.svg)](https://github.com/kazilab/MetalloGraph/actions/workflows/ci.yml)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

Build, curate, analyze, and export heavy metal carcinogen metabolism knowledge graphs.

MetalloGraph maps the metabolism, DNA damage, repair pathways, and susceptibility modifiers associated with IARC heavy metal carcinogens, with a core focus on arsenic, cadmium, chromium(VI), nickel, and beryllium. The package also includes scientific extension modules for expanded metal coverage, oxidative stress biomarkers, population-aware pharmacogenomics, tissue-specific pathway views, toxicokinetic/toxicodynamic modeling, and cross-species extrapolation.

Part of the CarcinoGenomic Platform, a multi-layer pipeline for individualized carcinogen metabolism risk assessment from germline DNA.

Version: **0.0.1**  
Developed by: **Data analysis team @ KaziLab**  
Contact: **metallograph@kazilab.se**  
Copyright: **KaziLab**

## Acknowledgement

Parts of this documentation and code were created with assistance from ChatGPT Codex and Claude Code.

## What Ships in the Repo

MetalloGraph includes:

- A curated reference graph with **122 nodes** and **144 edges**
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

- `MetalloGraph.population_genomics` provides allele-frequency lookups, population risk profiles, and population-aware panel builders
- `MetalloGraph.tissue_subgraphs` extracts tissue-focused pathway slices and compares tissue metabolism capacity
- `MetalloGraph.oxidative_stress` models ROS pathways, oxidative stress biomarkers, and biomarker-based risk summaries
- `MetalloGraph.expanded_metals` adds lead, mercury, cobalt, and antimony profiles with IARC classifications and co-exposure helpers
- `MetalloGraph.tk_td_modeling` provides simplified TK/TD scenario modeling and dose metrics
- `MetalloGraph.cross_species` provides allometric scaling and uncertainty-factor helpers for extrapolation
- `MetalloGraph.figure_architecture` and related figure modules generate publication-style summaries

## Project Structure

```text
MetalloGraph/
├── __init__.py
├── app.py
├── branding.py
├── config.py
├── engine.py
├── exporter.py
├── graph_analysis.py
├── graph_filters.py
├── grounding.py
├── llm_backend.py
├── llm_extractor.py
├── models.py
├── population_genomics.py
├── tissue_subgraphs.py
├── oxidative_stress.py
├── expanded_metals.py
├── tk_td_modeling.py
├── cross_species.py
├── figure_architecture.py
├── pharmacogenomic_risk_figure.py
├── exemplar_pathways_figure.py
├── androgen_publication_figure.py
├── reference_data.py
├── storage.py
├── viewer_dash.py
├── db_clients/
├── map/
├── temp_kg/
examples/
├── bap_graph.json
├── build_bap_graph.py
├── mode_visibility_demo.py
├── population_and_tissue_demo.py
├── oxidative_stress_and_expanded_metals_demo.py
docs/
tests/
```

## Documentation

Build the Sphinx docs locally with:

```bash
pip install -r docs/requirements.txt
sphinx-build -b html docs docs/_build/html
```

## Development

```bash
pip install -e ".[all]"
pytest
ruff check .
mypy MetalloGraph/
```

## License

MIT
