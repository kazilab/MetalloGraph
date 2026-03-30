MetalloGraph
============

**MetalloGraph** is a Python toolkit for building, curating, and exporting
heavy metal carcinogen metabolism knowledge graphs using LLM-powered extraction,
curated reference content, and manual entry.

MetalloGraph maps the metabolism, DNA damage, and repair pathways of IARC
Group 1 heavy metal carcinogens — **Arsenic, Cadmium, Chromium(VI), Nickel,
and Beryllium** — together with the pharmacogenomic variants that modulate
individual susceptibility.

Part of the **CarcinoGenomic Platform** — a 5-layer computational pipeline
for individualized carcinogen metabolism risk assessment from germline DNA.

Version: **0.0.1**
Developed by: **Data analysis team @ KaziLab**
Contact: **metallograph@kazilab.se**
Copyright: **KaziLab**

The current release ships with a curated reference graph of **122 nodes**
and **144 edges**, plus scientific extension modules for expanded metal
coverage, oxidative stress biomarkers, population genomics, tissue-specific
subgraphs, toxicokinetic/toxicodynamic modeling, and cross-species scaling.

MetalloGraph separates two control layers:

- **Graph mode** for ingestion: ``exploratory`` or ``strict``
- **Graph visibility** for viewing and export: ``all``, ``validated_only``, or ``exploratory_only``

.. note::

   This project is under active development.

.. note::

   Parts of this documentation and code were created with assistance from
   ChatGPT Codex and Claude Code.

.. toctree::
   :maxdepth: 2
   :caption: Getting Started

   quickstart
   deployment

.. toctree::
   :maxdepth: 2
   :caption: User Guide

   schema
   gene-panels
   scientific-extensions

.. toctree::
   :maxdepth: 2
   :caption: API Reference

   api/config
   api/models
   api/engine
   api/graph_analysis
   api/exporter
   api/cytoscape_adapter
   api/viewer_dash
   api/graph_filters
   api/grounding
   api/llm_backend
   api/llm_extractor
   api/db_clients
   api/seeder
   api/example_graphs
   api/figure_architecture
   api/androgen_publication_figure
   api/exemplar_pathways_figure
   api/pharmacogenomic_risk_figure
   api/population_genomics
   api/tissue_subgraphs
   api/oxidative_stress
   api/expanded_metals
   api/tk_td_modeling
   api/cross_species
   api/reference_data
   api/storage

.. toctree::
   :maxdepth: 1
   :caption: Project

   changelog
