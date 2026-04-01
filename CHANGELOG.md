# Changelog

All notable changes to MetalloGraph will be documented in this file.

## [0.0.1] - 2026-03-29

### Added

- **MetalloGraph** — forked from ExposoGraph and rebranded as MetalloGraph,
  a heavy metal carcinogen-gene knowledge graph builder
- **Heavy Metals Expansion** — integrated `heavy_metals_package` adding 5 IARC
  Group 1 heavy metal carcinogens (Arsenic, Cadmium, Chromium(VI), Nickel,
  Beryllium) with 26 new nodes and 44 new edges connecting to 12 existing
  reference enzymes
- **New `exposure` field** on Node model for carcinogen exposure source tracking
- **8 new enzyme nodes**: AS3MT, GSTO1, GSTO2, MT1A, MT2A, HLA-DPB1, PARP1,
  SLC11A1
- **8 new metabolite nodes**: MMA(III), MMA(V), DMA(V), Cr(III), Cr(V),
  Ascorbate-Cr(III), Cd-Metallothionein, ROS (metal-induced)
- **4 new DNA adduct nodes**: 8-OHdG, Binary Cr(III)-DNA, Asc-Cr(III)-DNA,
  Ni-DNA-Protein crosslinks
- **1 new pathway node**: Heavy Metal Carcinogenesis
- **Pharmacogenomic annotations** for arsenic, cadmium, chromium, nickel,
  and beryllium metabolism variants

### Changed

- Full package rename from ExposoGraph to MetalloGraph across all source,
  tests, docs, configs, and viewer templates
- Updated branding tagline to "Heavy Metal Carcinogen-Gene Knowledge Graph
  Builder"
- Added `heavy-metal` keyword to pyproject.toml
- `add_heavy_metals.py` rewritten to use correct MetalloGraph API
  (`GraphEngine`, proper Node/Edge models, merge into reference graph)
- Heavy metals JSON data fields aligned with Node model (`source` → `source_db`,
  `evidence_tier` → `tier`)
