"""Tissue-specific subgraph extraction and analysis.

Provides functions to extract tissue-specific subgraphs from the knowledge graph,
analyze tissue-specific metabolism, and identify cancer site-specific pathways.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Any

from .engine import GraphEngine
from .graph_analysis import MetabolismChain, metabolism_chain
from .models import EdgeType, KnowledgeGraph, Node, NodeType


class TissueType(str, Enum):
    """Major tissues/organs relevant to metal carcinogenesis."""

    LIVER = "liver"
    LUNG = "lung"
    KIDNEY = "kidney"
    BLADDER = "bladder"
    SKIN = "skin"
    PROSTATE = "prostate"
    BREAST = "breast"
    COLON = "colon"
    ESOPHAGUS = "esophagus"
    STOMACH = "stomach"
    PANCREAS = "pancreas"
    BRAIN = "brain"
    BONE_MARROW = "bone_marrow"
    LYMPHOCYTES = "lymphocytes"
    NASAL_MUCOSA = "nasal_mucosa"
    INTESTINE = "intestine"
    PLEURA = "pleura"
    PLACENTA = "placenta"
    UTERUS = "uterus"


class CancerSite(str, Enum):
    """Cancer sites with established metal carcinogen associations."""

    LUNG_ADENOCARCINOMA = "lung_adenocarcinoma"
    LUNG_SQUAMOUS = "lung_squamous_cell_carcinoma"
    BLADDER_UROTHELIAL = "bladder_urothelial_carcinoma"
    SKIN_SQUAMOUS = "skin_squamous_cell_carcinoma"
    PROSTATE_ADENOCARCINOMA = "prostate_adenocarcinoma"
    BREAST_CARCINOMA = "breast_carcinoma"
    KIDNEY_RENAL_CELL = "kidney_renal_cell_carcinoma"
    LIVER_HEPATOCELLULAR = "liver_hepatocellular_carcinoma"
    COLON_ADENOCARCINOMA = "colon_adenocarcinoma"
    ESOPHAGEAL_SQUAMOUS = "esophageal_squamous_cell_carcinoma"
    NASAL_SINONASAL = "nasal_sinonasal_carcinoma"
    PLEURAL_MESOTHELIOMA = "pleural_mesothelioma"  # for beryllium


# Tissue expression patterns for metal metabolism genes
# Based on GTEx and tissue-specific expression databases
TISSUE_EXPRESSION_PATTERNS: dict[str, dict[str, Any]] = {
    # Phase I enzymes
    "CYP1A1": {
        "high": [TissueType.LUNG, TissueType.SKIN, TissueType.LYMPHOCYTES, TissueType.PLACENTA],
        "medium": [TissueType.LIVER],
        "low": [TissueType.KIDNEY, TissueType.COLON],
        "inducible": True,  # By AhR ligands (TCDD, PAHs)
    },
    "CYP1A2": {
        "high": [TissueType.LIVER],
        "medium": [],
        "low": [TissueType.LUNG],
        "inducible": True,
    },
    "CYP1B1": {
        "high": [TissueType.BREAST, TissueType.PROSTATE, TissueType.UTERUS, TissueType.LUNG],
        "medium": [TissueType.KIDNEY],
        "low": [TissueType.LIVER],
        "inducible": False,
    },
    "CYP2A6": {
        "high": [TissueType.LIVER, TissueType.NASAL_MUCOSA],
        "medium": [],
        "low": [TissueType.LUNG],
        "inducible": False,
    },
    "CYP2A13": {
        "high": [TissueType.LUNG, TissueType.NASAL_MUCOSA],
        "medium": [],
        "low": [],
        "inducible": False,
    },
    "CYP2E1": {
        "high": [TissueType.LIVER, TissueType.LUNG],
        "medium": [TissueType.KIDNEY, TissueType.BRAIN],
        "low": [TissueType.COLON],
        "inducible": True,  # By ethanol, acetone, isoniazid
    },
    "CYP3A4": {
        "high": [TissueType.LIVER, TissueType.INTESTINE],
        "medium": [TissueType.KIDNEY, TissueType.LUNG],
        "low": [TissueType.BRAIN],
        "inducible": True,
    },

    # Phase II enzymes
    "GSTM1": {
        "high": [TissueType.LIVER, TissueType.LUNG, TissueType.BRAIN],
        "medium": [TissueType.KIDNEY],
        "low": [],
        "inducible": True,
    },
    "GSTT1": {
        "high": [TissueType.LIVER, TissueType.KIDNEY],
        "medium": [TissueType.BONE_MARROW],
        "low": [],
        "inducible": False,
    },
    "GSTP1": {
        "high": [TissueType.LUNG, TissueType.BRAIN, TissueType.PLACENTA],
        "medium": [TissueType.LIVER, TissueType.KIDNEY],
        "low": [],
        "inducible": True,
    },
    "NQO1": {
        "high": [TissueType.LIVER, TissueType.LUNG, TissueType.COLON],
        "medium": [TissueType.KIDNEY],
        "low": [],
        "inducible": True,  # By Nrf2 activators
    },
    "NAT2": {
        "high": [TissueType.LIVER, TissueType.INTESTINE],
        "medium": [],
        "low": [TissueType.BLADDER, TissueType.COLON],
        "inducible": False,
    },
    "EPHX1": {
        "high": [TissueType.LIVER, TissueType.LUNG],
        "medium": [TissueType.KIDNEY],
        "low": [],
        "inducible": False,
    },
    "UGT1A1": {
        "high": [TissueType.LIVER, TissueType.INTESTINE],
        "medium": [TissueType.KIDNEY],
        "low": [],
        "inducible": True,
    },

    # Arsenic metabolism
    "AS3MT": {
        "high": [TissueType.LIVER, TissueType.KIDNEY],
        "medium": [TissueType.LUNG, TissueType.SKIN],
        "low": [TissueType.BRAIN],
        "inducible": False,
    },
    "GSTO1": {
        "high": [TissueType.LIVER, TissueType.KIDNEY],
        "medium": [TissueType.LUNG],
        "low": [TissueType.BRAIN],
        "inducible": False,
    },
    "GSTO2": {
        "high": [TissueType.LIVER, TissueType.KIDNEY],
        "medium": [],
        "low": [],
        "inducible": False,
    },

    # Cadmium metabolism
    "MT1A": {
        "high": [TissueType.LIVER, TissueType.KIDNEY],
        "medium": [TissueType.PANCREAS, TissueType.INTESTINE],
        "low": [TissueType.BRAIN],
        "inducible": True,  # By metal exposure
    },
    "MT2A": {
        "high": [TissueType.LIVER, TissueType.KIDNEY],
        "medium": [TissueType.PANCREAS],
        "low": [TissueType.BRAIN],
        "inducible": True,
    },

    # DNA repair - ubiquitous but with tissue differences
    "XRCC1": {
        "high": [TissueType.LIVER, TissueType.LUNG, TissueType.KIDNEY],
        "medium": [],
        "low": [],
        "ubiquitous": True,
    },
    "OGG1": {
        "high": [TissueType.LIVER, TissueType.LUNG],
        "medium": [TissueType.KIDNEY],
        "low": [],
        "ubiquitous": True,
        "mitochondrial": True,
    },
    "XPC": {
        "high": [TissueType.SKIN, TissueType.LIVER],
        "medium": [TissueType.LUNG],
        "low": [],
        "ubiquitous": True,
    },
    "ERCC2": {
        "high": [TissueType.LIVER, TissueType.LUNG],
        "medium": [],
        "low": [],
        "ubiquitous": True,
    },
    "MGMT": {
        "high": [TissueType.LIVER, TissueType.COLON, TissueType.BRAIN],
        "medium": [TissueType.LUNG],
        "low": [],
        "ubiquitous": True,
    },

    # Immune/HLA
    "HLA-DPB1": {
        "high": [TissueType.LYMPHOCYTES, TissueType.LUNG],
        "medium": [],
        "low": [],
        "immune_restricted": True,
    },
}

# Cancer site-specific metal associations
CANCER_SITE_METAL_PROFILES: dict[CancerSite, dict[str, Any]] = {
    CancerSite.LUNG_ADENOCARCINOMA: {
        "primary_metals": ["Arsenic", "Chromium(VI)", "Nickel"],
        "key_genes": ["CYP1A1", "CYP2A13", "GSTM1", "GSTT1", "OGG1", "XRCC1"],
        "mechanisms": ["DNA_adducts", "ROS", "chromosomal_instability"],
        "tissues": [TissueType.LUNG, TissueType.NASAL_MUCOSA],
    },
    CancerSite.LUNG_SQUAMOUS: {
        "primary_metals": ["Arsenic", "Nickel", "Chromium(VI)"],
        "key_genes": ["CYP1A1", "CYP2A6", "GSTM1", "GSTP1", "OGG1", "XPC"],
        "mechanisms": ["DNA_adducts", "inflammation", "TP53_mutations"],
        "tissues": [TissueType.LUNG, TissueType.SKIN],
    },
    CancerSite.BLADDER_UROTHELIAL: {
        "primary_metals": ["Arsenic"],
        "key_genes": ["AS3MT", "GSTO1", "GSTM1", "GSTT1", "NAT2", "XRCC1"],
        "mechanisms": ["DNA_adducts", "oxidative_stress", "chromosomal_instability"],
        "tissues": [TissueType.BLADDER, TissueType.KIDNEY],
    },
    CancerSite.SKIN_SQUAMOUS: {
        "primary_metals": ["Arsenic"],
        "key_genes": ["CYP1A1", "GSTM1", "GSTP1", "OGG1", "XPC"],
        "mechanisms": ["DNA_adducts", "ROS", "immune_suppression"],
        "tissues": [TissueType.SKIN],
    },
    CancerSite.PROSTATE_ADENOCARCINOMA: {
        "primary_metals": ["Cadmium"],
        "key_genes": ["MT1A", "MT2A", "CYP1B1", "SRD5A2", "GSTP1"],
        "mechanisms": ["androgen_signaling", "DNA_repair_inhibition", "epigenetic_changes"],
        "tissues": [TissueType.PROSTATE],
    },
    CancerSite.KIDNEY_RENAL_CELL: {
        "primary_metals": ["Cadmium", "Lead"],
        "key_genes": ["MT1A", "MT2A", "CYP2E1", "GSTT1", "NQO1"],
        "mechanisms": ["oxidative_stress", "mitochondrial_dysfunction", "VHL_pathway"],
        "tissues": [TissueType.KIDNEY],
    },
    CancerSite.LIVER_HEPATOCELLULAR: {
        "primary_metals": ["Arsenic"],
        "key_genes": ["CYP1A2", "CYP2E1", "CYP3A4", "GSTM1", "GSTT1", "NAT2"],
        "mechanisms": ["metabolic_activation", "hepatotoxicity", "cirrhosis"],
        "tissues": [TissueType.LIVER],
    },
    CancerSite.NASAL_SINONASAL: {
        "primary_metals": ["Nickel", "Chromium(VI)"],
        "key_genes": ["CYP2A6", "CYP2A13", "GSTM1", "GSTP1"],
        "mechanisms": ["DNA_protein_crosslinks", "epigenetic_silencing"],
        "tissues": [TissueType.NASAL_MUCOSA],
    },
    CancerSite.PLEURAL_MESOTHELIOMA: {
        "primary_metals": ["Beryllium"],
        "key_genes": ["HLA-DPB1"],
        "mechanisms": ["immune_mediated", "fibrosis", "genomic_instability"],
        "tissues": [TissueType.LUNG, TissueType.PLEURA],
    },
}


@dataclass
class TissueMetabolismProfile:
    """Metabolic capacity profile for a tissue."""

    tissue: TissueType
    phase_i_capacity: dict[str, float] = field(default_factory=dict)
    phase_ii_capacity: dict[str, float] = field(default_factory=dict)
    dna_repair_capacity: dict[str, float] = field(default_factory=dict)
    metal_specific_pathways: dict[str, float] = field(default_factory=dict)
    overall_risk_score: float = 0.0


# ── Core Functions ──────────────────────────────────────────────────────────


def get_tissue_expression_level(gene: str, tissue: TissueType) -> str:
    """Get expression level of a gene in a specific tissue.

    Args:
        gene: Gene symbol
        tissue: Tissue type

    Returns:
        Expression level: "high", "medium", "low", or "unknown"
    """
    if gene not in TISSUE_EXPRESSION_PATTERNS:
        return "unknown"

    pattern = TISSUE_EXPRESSION_PATTERNS[gene]

    if tissue in pattern.get("high", []):
        return "high"
    elif tissue in pattern.get("medium", []):
        return "medium"
    elif tissue in pattern.get("low", []):
        return "low"

    # Check if ubiquitous
    if pattern.get("ubiquitous", False):
        return "medium"  # Baseline expression

    return "low"


def get_genes_by_tissue(tissue: TissueType, min_level: str = "medium") -> list[str]:
    """Get genes expressed in a tissue above threshold.

    Args:
        tissue: Target tissue
        min_level: Minimum expression level ("high", "medium", or "low")

    Returns:
        List of gene symbols
    """
    level_priority = {"high": 3, "medium": 2, "low": 1, "unknown": 0}
    min_priority = level_priority.get(min_level, 2)

    genes = []
    for gene, pattern in TISSUE_EXPRESSION_PATTERNS.items():
        level = get_tissue_expression_level(gene, tissue)
        if level_priority.get(level, 0) >= min_priority:
            genes.append(gene)

    return sorted(genes)


def extract_tissue_subgraph(
    engine: GraphEngine,
    tissue: TissueType,
    include_carcinogens: list[str] | None = None,
) -> KnowledgeGraph:
    """Extract a tissue-specific subgraph from the full knowledge graph.

    Args:
        engine: Full graph engine
        tissue: Target tissue
        include_carcinogens: Optional list of carcinogen IDs to focus on

    Returns:
        Tissue-specific KnowledgeGraph

    Example:
        >>> engine = GraphEngine()
        >>> engine.load(full_graph)
        >>> lung_graph = extract_tissue_subgraph(engine, TissueType.LUNG)
    """
    # Get genes expressed in this tissue
    tissue_genes = set(get_genes_by_tissue(tissue, min_level="low"))

    # Add tissue node itself if it exists
    tissue_nodes = []
    tissue_node_id = tissue.value

    # Find all relevant nodes
    for node_id in engine.G.nodes:
        node_data = engine.get_node(node_id)
        if node_data is None:
            continue

        # Include tissue node
        if node_id == tissue_node_id or node_data.get("type") == "Tissue":
            if tissue_node_id in node_id or node_data.get("id") == tissue_node_id:
                tissue_nodes.append(node_id)

        # Include genes expressed in tissue
        if node_id in tissue_genes:
            tissue_nodes.append(node_id)

        # Include specified carcinogens
        if include_carcinogens and node_id in include_carcinogens:
            tissue_nodes.append(node_id)

        # Include carcinogens with tissue annotation
        if node_data.get("type") == "Carcinogen":
            exposure = node_data.get("exposure", "")
            if tissue.value in exposure.lower():
                tissue_nodes.append(node_id)

        # Include metabolites and adducts connected to tissue genes
        if node_data.get("type") in ("Metabolite", "DNA_Adduct"):
            # Will be filtered by edge connections below
            pass

    # Deduplicate
    tissue_nodes = list(set(tissue_nodes))

    # Find edges connecting tissue nodes
    tissue_edges = []
    for u, v, data in engine.G.edges(data=True):
        # Include edges between tissue-expressed nodes
        if u in tissue_nodes or v in tissue_nodes:
            tissue_edges.append((u, v, dict(data)))

    # Also include metabolites, adducts, and referenced carcinogens
    connected_nodes = set()
    carcinogen_refs = set()
    for u, v, data in tissue_edges:
        etype = data.get("type", "")
        if etype in ("ACTIVATES", "DETOXIFIES", "FORMS_ADDUCT"):
            if u not in tissue_nodes:
                connected_nodes.add(u)
            if v not in tissue_nodes:
                connected_nodes.add(v)
        # Track carcinogen references from edges
        if data.get("carcinogen"):
            carcinogen_refs.add(data["carcinogen"])

    # Include carcinogen nodes that are referenced by edges
    for ref in carcinogen_refs:
        if ref in engine.G:
            connected_nodes.add(ref)

    # Final node list
    final_nodes = list(set(tissue_nodes) | connected_nodes)

    # Build KnowledgeGraph
    nodes = []
    for node_id in final_nodes:
        data = engine.get_node(node_id)
        if data:
            # Add tissue expression annotation to detail field
            if data.get("type") in ("Enzyme", "Gene"):
                expr_level = get_tissue_expression_level(node_id, tissue)
                existing_detail = data.get("detail", "")
                tissue_info = f"[{tissue.value} expression: {expr_level}]"
                if existing_detail:
                    data["detail"] = f"{existing_detail} | {tissue_info}"
                else:
                    data["detail"] = tissue_info
            nodes.append(Node(**data))

    edges = []
    for u, v, data in tissue_edges:
        if u in final_nodes and v in final_nodes:
            from .models import Edge, EdgeType
            # Remove source/target from data to avoid duplication
            edge_data = {k: v for k, v in data.items() if k not in ("type", "source", "target")}
            edges.append(Edge(
                source=u,
                target=v,
                type=EdgeType(data.get("type", "CUSTOM")),
                **edge_data
            ))

    return KnowledgeGraph(nodes=nodes, edges=edges)


def build_cancer_site_subgraph(
    engine: GraphEngine,
    cancer_site: CancerSite,
) -> KnowledgeGraph:
    """Build a cancer site-specific subgraph with relevant metals and pathways.

    Args:
        engine: Full graph engine
        cancer_site: Target cancer site

    Returns:
        Cancer site-specific KnowledgeGraph
    """
    profile = CANCER_SITE_METAL_PROFILES.get(cancer_site)
    if not profile:
        return KnowledgeGraph(nodes=[], edges=[])

    # Get primary metals and key genes for this cancer site
    primary_metals = profile["primary_metals"]
    key_genes = profile["key_genes"]
    tissues = profile["tissues"]

    # Find nodes
    nodes_to_include = set()

    for node_id in engine.G.nodes:
        node_data = engine.get_node(node_id)
        if node_data is None:
            continue

        # Include primary carcinogens (by label matching)
        if node_data.get("type") == "Carcinogen":
            label = node_data.get("label", "").upper()
            for metal in primary_metals:
                if metal.upper().replace("(", "").replace(")", "") in label:
                    nodes_to_include.add(node_id)

        # Include key genes
        if node_id in key_genes:
            nodes_to_include.add(node_id)

        # Include tissue nodes
        for tissue in tissues:
            if tissue.value in node_id.lower():
                nodes_to_include.add(node_id)

    # Find connected nodes (metabolites, adducts)
    connected = set()
    for u, v, data in engine.G.edges(data=True):
        etype = data.get("type", "")
        if u in nodes_to_include or v in nodes_to_include:
            if etype in ("ACTIVATES", "DETOXIFIES", "FORMS_ADDUCT", "REPAIRS", "PATHWAY"):
                connected.add(u)
                connected.add(v)

    final_nodes = nodes_to_include | connected

    # Build graph
    nodes = []
    for node_id in final_nodes:
        data = engine.get_node(node_id)
        if data:
            # Add cancer site annotation to detail field
            is_primary = node_id in key_genes or node_id in nodes_to_include
            existing_detail = data.get("detail", "")
            site_info = f"[Cancer site: {cancer_site.value}"
            if is_primary:
                site_info += " (primary)]"
            else:
                site_info += "]"
            if existing_detail:
                data["detail"] = f"{existing_detail} | {site_info}"
            else:
                data["detail"] = site_info
            nodes.append(Node(**data))

    edges = []
    for u, v, data in engine.G.edges(data=True):
        if u in final_nodes and v in final_nodes:
            from .models import Edge, EdgeType
            # Remove source/target from data to avoid duplication
            edge_data = {k: v for k, v in data.items() if k not in ("type", "source", "target")}
            edges.append(Edge(
                source=u,
                target=v,
                type=EdgeType(data.get("type", "CUSTOM")),
                **edge_data
            ))

    return KnowledgeGraph(nodes=nodes, edges=edges)


def tissue_metabolism_chain(
    engine: GraphEngine,
    carcinogen_id: str,
    tissue: TissueType,
) -> MetabolismChain:
    """Extract metabolism chain for a carcinogen in a specific tissue.

    Only includes enzymes and pathways relevant to the specified tissue.

    Args:
        engine: Graph engine
        carcinogen_id: Carcinogen to analyze
        tissue: Target tissue

    Returns:
        Tissue-filtered MetabolismChain
    """
    # Get full metabolism chain
    full_chain = metabolism_chain(engine, carcinogen_id)

    # Get tissue-expressed genes
    tissue_genes = set(get_genes_by_tissue(tissue, min_level="low"))

    # Filter chain edges to only those involving tissue-expressed enzymes
    filtered_edges = []
    for edge in full_chain.edges:
        source = edge.get("source", "")
        target = edge.get("target", "")

        # Include if source or target is tissue-expressed or not a gene
        source_in_tissue = source in tissue_genes or source == carcinogen_id
        target_is_not_gene = engine.get_node(target) and engine.get_node(target).get("type") != "Enzyme"

        if source_in_tissue or target_is_not_gene:
            # Add tissue expression annotation
            edge_copy = dict(edge)
            if source in tissue_genes:
                expr = get_tissue_expression_level(source, tissue)
                edge_copy["source_tissue_expression"] = expr
            filtered_edges.append(edge_copy)

    # Create filtered chain
    chain = MetabolismChain(carcinogen_id=carcinogen_id)
    chain.edges = filtered_edges

    # Get unique nodes from filtered edges
    node_ids = set()
    for edge in filtered_edges:
        node_ids.add(edge.get("source"))
        node_ids.add(edge.get("target"))
    chain.node_ids = sorted([n for n in node_ids if n])

    return chain


def calculate_tissue_metabolism_capacity(
    engine: GraphEngine,
    tissue: TissueType,
    carcinogen_id: str | None = None,
) -> TissueMetabolismProfile:
    """Calculate the metabolic capacity profile for a tissue.

    Args:
        engine: Graph engine
        tissue: Target tissue
        carcinogen_id: Optional carcinogen to focus on

    Returns:
        TissueMetabolismProfile with capacity scores
    """
    profile = TissueMetabolismProfile(tissue=tissue)

    # Get tissue-expressed genes with expression weights
    tissue_genes = get_genes_by_tissue(tissue, min_level="low")
    expr_weights = {"high": 1.0, "medium": 0.7, "low": 0.4, "unknown": 0.2}

    for gene in tissue_genes:
        level = get_tissue_expression_level(gene, tissue)
        weight = expr_weights.get(level, 0.2)

        node_data = engine.get_node(gene)
        if not node_data:
            continue

        phase = node_data.get("phase")
        role = node_data.get("role", "")

        # Categorize by phase
        if phase == "I":
            profile.phase_i_capacity[gene] = weight
        elif phase == "II":
            profile.phase_ii_capacity[gene] = weight
        elif role == "Repair":
            profile.dna_repair_capacity[gene] = weight

        # Metal-specific pathways
        if gene in ("AS3MT", "GSTO1", "GSTO2"):
            profile.metal_specific_pathways["arsenic_metabolism"] = max(
                profile.metal_specific_pathways.get("arsenic_metabolism", 0),
                weight
            )
        elif gene in ("MT1A", "MT2A"):
            profile.metal_specific_pathways["cadmium_detoxification"] = max(
                profile.metal_specific_pathways.get("cadmium_detoxification", 0),
                weight
            )
        elif gene == "HLA-DPB1":
            profile.metal_specific_pathways["beryllium_sensitivity"] = weight

    # Calculate overall risk score
    # Higher activation capacity + lower repair capacity = higher risk
    activation_score = sum(profile.phase_i_capacity.values())
    detox_score = sum(profile.phase_ii_capacity.values())
    repair_score = sum(profile.dna_repair_capacity.values())

    # Risk score: activation / (detox + repair + 1) normalized
    denominator = detox_score + repair_score + 1
    raw_score = activation_score / denominator
    profile.overall_risk_score = min(raw_score, 10.0)  # Cap at 10

    return profile


def compare_tissue_metabolism(
    engine: GraphEngine,
    carcinogen_id: str,
    tissues: list[TissueType],
) -> dict[str, Any]:
    """Compare metabolism across multiple tissues for a carcinogen.

    Args:
        engine: Graph engine
        carcinogen_id: Carcinogen to analyze
        tissues: List of tissues to compare

    Returns:
        Comparison dictionary with tissue rankings
    """
    comparisons = []

    for tissue in tissues:
        chain = tissue_metabolism_chain(engine, carcinogen_id, tissue)
        capacity = calculate_tissue_metabolism_capacity(engine, tissue, carcinogen_id)

        comparisons.append({
            "tissue": tissue.value,
            "activation_edges": len(chain.activation_edges),
            "detox_edges": len(chain.detox_edges),
            "adduct_edges": len(chain.adduct_edges),
            "repair_edges": len(chain.repair_edges),
            "phase_i_capacity": sum(capacity.phase_i_capacity.values()),
            "phase_ii_capacity": sum(capacity.phase_ii_capacity.values()),
            "dna_repair_capacity": sum(capacity.dna_repair_capacity.values()),
            "risk_score": capacity.overall_risk_score,
        })

    # Rank by risk score
    comparisons.sort(key=lambda x: x["risk_score"], reverse=True)

    return {
        "carcinogen": carcinogen_id,
        "tissue_rankings": comparisons,
        "highest_risk_tissue": comparisons[0]["tissue"] if comparisons else None,
        "lowest_risk_tissue": comparisons[-1]["tissue"] if comparisons else None,
    }


def get_metal_cancer_site_associations(metal: str) -> list[CancerSite]:
    """Get cancer sites associated with a specific metal.

    Args:
        metal: Metal name (e.g., "Arsenic", "Cadmium")

    Returns:
        List of associated CancerSite values
    """
    sites = []
    for site, profile in CANCER_SITE_METAL_PROFILES.items():
        for primary_metal in profile["primary_metals"]:
            if metal.lower() in primary_metal.lower():
                sites.append(site)
                break
    return sites


def build_multi_tissue_pathway(
    engine: GraphEngine,
    carcinogen_id: str,
    source_tissue: TissueType,
    target_tissue: TissueType,
) -> dict[str, Any]:
    """Trace a carcinogen pathway from absorption to target organ.

    Args:
        engine: Graph engine
        carcinogen_id: Carcinogen to trace
        source_tissue: Entry tissue (e.g., LUNG for inhalation)
        target_tissue: Target tissue for carcinogenesis

    Returns:
        Multi-tissue pathway analysis
    """
    # Get metabolism chains for each tissue
    source_chain = tissue_metabolism_chain(engine, carcinogen_id, source_tissue)
    target_chain = tissue_metabolism_chain(engine, carcinogen_id, target_tissue)

    # Identify transport routes (if any transporters in graph)
    transporters = []
    for node_id in engine.G.nodes:
        node_data = engine.get_node(node_id)
        if node_data and node_data.get("role") == "Transport":
            transporters.append(node_id)

    return {
        "carcinogen": carcinogen_id,
        "source_tissue": source_tissue.value,
        "target_tissue": target_tissue.value,
        "source_metabolism": {
            "activation_count": len(source_chain.activation_edges),
            "detox_count": len(source_chain.detox_edges),
        },
        "target_metabolism": {
            "activation_count": len(target_chain.activation_edges),
            "adduct_count": len(target_chain.adduct_edges),
            "repair_count": len(target_chain.repair_edges),
        },
        "transporters_available": transporters,
        "notes": (
            f"{carcinogen_id} enters via {source_tissue.value}, "
            f"metabolized ({len(source_chain.activation_edges)} activation steps), "
            f"causes damage in {target_tissue.value} "
            f"({len(target_chain.adduct_edges)} adduct-forming pathways)"
        ),
    }
