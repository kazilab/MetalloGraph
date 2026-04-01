"""Tests for MetalloGraph.expanded_metals module."""

import pytest

from MetalloGraph.expanded_metals import (
    EXPANDED_METALS,
    EXPANDED_METAL_EDGES,
    EXPANDED_METAL_ENZYMES,
    EXPANDED_METAL_METABOLITES,
    EXPANDED_METAL_NODES,
    EXPANDED_METAL_TRANSPORTERS,
    IARCGroup,
    MetalProfile,
    build_expanded_metal_graph,
    get_all_expanded_metals,
    get_co_exposure_profile,
    get_expanded_metal_os_integration,
    get_metal_profile,
    get_metal_specific_nodes,
    get_metals_by_iarc_group,
    integrate_with_core_metals,
    load_heavy_metal_reference_graph,
    merge_heavy_metal_reference_into,
)
from MetalloGraph.models import KnowledgeGraph, Node, NodeType, Edge, EdgeType


class TestIARCGroup:
    def test_group_values(self):
        assert IARCGroup.GROUP_1.value == "Group 1"
        assert IARCGroup.GROUP_2A.value == "Group 2A"
        assert IARCGroup.GROUP_2B.value == "Group 2B"


class TestMetalProfile:
    def test_profile_creation(self):
        profile = MetalProfile(
            symbol="Pb",
            name="Lead",
            atomic_number=82,
            iarc_group=IARCGroup.GROUP_2A,
            primary_exposure_routes=["inhalation"],
            target_organs=["kidney", "brain"],
            half_life_days=30 * 365,
            key_health_effects=["nephrotoxicity"],
            metabolism_genes=["ALAD"],
            transport_genes=["DMT1"],
            detoxification_pathway="Bone storage",
            oxidative_stress_mechanism="Inhibition of ALAD",
            epigenetic_effects=["DNA methylation"],
        )
        assert profile.symbol == "Pb"
        assert profile.atomic_number == 82


class TestExpandedMetalDatabase:
    def test_all_four_metals_present(self):
        assert "Lead" in EXPANDED_METALS
        assert "Mercury" in EXPANDED_METALS
        assert "Cobalt" in EXPANDED_METALS
        assert "Antimony" in EXPANDED_METALS

    def test_lead_profile(self):
        profile = EXPANDED_METALS["Lead"]
        assert profile.symbol == "Pb"
        assert profile.atomic_number == 82
        assert profile.iarc_group == IARCGroup.GROUP_2A
        assert "ALAD" in profile.metabolism_genes
        assert "DMT1" in profile.transport_genes or "SLC11A2" in profile.transport_genes

    def test_mercury_profile(self):
        profile = EXPANDED_METALS["Mercury"]
        assert profile.symbol == "Hg"
        assert profile.iarc_group == IARCGroup.GROUP_2B
        assert "GSTM1" in profile.metabolism_genes
        assert "SEPP1" in profile.metabolism_genes

    def test_cobalt_profile(self):
        profile = EXPANDED_METALS["Cobalt"]
        assert profile.symbol == "Co"
        assert profile.iarc_group == IARCGroup.GROUP_2B
        assert "HIF1A" in profile.metabolism_genes
        assert "EGLN1" in profile.metabolism_genes

    def test_antimony_profile(self):
        profile = EXPANDED_METALS["Antimony"]
        assert profile.symbol == "Sb"
        assert profile.iarc_group == IARCGroup.GROUP_2B


class TestNodeDefinitions:
    def test_metal_nodes(self):
        metal_ids = {m["id"] for m in EXPANDED_METAL_NODES}
        assert "Pb" in metal_ids
        assert "Hg" in metal_ids
        assert "Co" in metal_ids
        assert "Sb" in metal_ids

    def test_enzyme_nodes(self):
        enzyme_ids = {e["id"] for e in EXPANDED_METAL_ENZYMES}
        assert "ALAD" in enzyme_ids
        assert "GPx" in enzyme_ids

    def test_transporter_nodes(self):
        transporter_ids = {t["id"] for t in EXPANDED_METAL_TRANSPORTERS}
        assert "DMT1_Pb" in transporter_ids

    def test_metabolite_nodes(self):
        metabolite_ids = {m["id"] for m in EXPANDED_METAL_METABOLITES}
        assert "delta_ALA" in metabolite_ids
        assert "GSH" in metabolite_ids


class TestGetMetalProfile:
    def test_get_lead(self):
        profile = get_metal_profile("Lead")
        assert profile is not None
        assert profile.symbol == "Pb"

    def test_get_unknown(self):
        profile = get_metal_profile("Unknown")
        assert profile is None


class TestGetAllExpandedMetals:
    def test_returns_all(self):
        metals = get_all_expanded_metals()
        assert len(metals) == 4
        symbols = {m.symbol for m in metals}
        assert symbols == {"Pb", "Hg", "Co", "Sb"}


class TestGetMetalsByIARCGroup:
    def test_group_2a(self):
        metals = get_metals_by_iarc_group(IARCGroup.GROUP_2A)
        assert len(metals) == 1
        assert metals[0].name == "Lead"

    def test_group_2b(self):
        metals = get_metals_by_iarc_group(IARCGroup.GROUP_2B)
        assert len(metals) == 3
        names = {m.name for m in metals}
        assert names == {"Mercury", "Cobalt", "Antimony"}


class TestBuildExpandedMetalGraph:
    def test_returns_graph(self):
        graph = build_expanded_metal_graph()
        assert isinstance(graph, KnowledgeGraph)
        assert len(graph.nodes) >= 122

    def test_contains_metal_nodes(self):
        graph = build_expanded_metal_graph()
        metal_nodes = [n for n in graph.nodes if n.id in ["Pb", "Hg", "Co", "Sb"]]
        assert len(metal_nodes) == 4

    def test_contains_edges(self):
        graph = build_expanded_metal_graph()
        assert len(graph.edges) >= 144

    def test_all_expansion_edges_merge_into_core(self):
        graph = build_expanded_metal_graph(include_core=True)
        node_ids = {n.id for n in graph.nodes}
        assert len(EXPANDED_METAL_EDGES) == 18
        for spec in EXPANDED_METAL_EDGES:
            assert spec["source"] in node_ids, spec
            assert spec["target"] in node_ids, spec

    def test_standalone_mode_omits_cross_core_edges(self):
        graph = build_expanded_metal_graph(include_core=False)
        assert len(graph.nodes) < 122
        assert len(graph.edges) < len(EXPANDED_METAL_EDGES)

    def test_valid_edge_references(self):
        graph = build_expanded_metal_graph()
        node_ids = {n.id for n in graph.nodes}
        for edge in graph.edges:
            assert edge.source in node_ids, f"Edge source {edge.source} not in nodes"
            assert edge.target in node_ids, f"Edge target {edge.target} not in nodes"


class TestHeavyMetalReferenceGraph:
    def test_load_reference_graph_matches_module01_counts(self):
        graph = load_heavy_metal_reference_graph()
        node_ids = {node.id for node in graph.nodes}

        assert len(graph.nodes) == 122
        assert len(graph.edges) == 144
        assert {"As", "Cd", "CrVI", "Ni", "Be", "AS3MT", "metal_carcinogenesis"} <= node_ids

    def test_merge_reference_into_showcase_preserves_existing_nodes(self):
        showcase = KnowledgeGraph(
            nodes=[Node(id="DMBA", label="DMBA", type=NodeType.CARCINOGEN)],
            edges=[],
        )

        combined = merge_heavy_metal_reference_into(showcase)
        node_ids = {node.id for node in combined.nodes}

        assert len(combined.nodes) == 122
        assert len(combined.edges) == 144
        assert "DMBA" in node_ids
        assert {"As", "Cd", "CrVI", "Ni", "Be"} <= node_ids


class TestGetMetalSpecificNodes:
    def test_lead_specific(self):
        nodes, edges = get_metal_specific_nodes("Pb")  # Use symbol, not name
        assert len(nodes) > 0
        node_ids = {n.id for n in nodes}
        assert "Pb" in node_ids

    def test_mercury_specific(self):
        nodes, edges = get_metal_specific_nodes("Hg")
        assert len(nodes) > 0
        node_ids = {n.id for n in nodes}
        assert "Hg" in node_ids


class TestIntegrateWithCoreMetals:
    def test_integration(self):
        # Create a minimal core graph
        core = KnowledgeGraph(
            nodes=[
                Node(id="As", label="Arsenic", type=NodeType.CARCINOGEN),
                Node(id="GSTM1", label="GSTM1", type=NodeType.ENZYME),
            ],
            edges=[
                Edge(source="As", target="GSTM1", type=EdgeType.INDUCES),
            ],
        )

        combined = integrate_with_core_metals(core)

        # Should have more nodes now
        assert len(combined.nodes) > len(core.nodes)

        # Should have the original nodes
        node_ids = {n.id for n in combined.nodes}
        assert "As" in node_ids

        # Should have expanded metal nodes
        assert "Pb" in node_ids
        assert "Hg" in node_ids


class TestGetCoExposureProfile:
    def test_arsenic_antimony_pair(self):
        profile = get_co_exposure_profile(["Arsenic", "Antimony"])
        assert len(profile["co_exposure_scenarios"]) > 0
        assert profile["co_exposure_scenarios"][0]["metals"] == ["Arsenic", "Antimony"]

    def test_no_known_pair(self):
        profile = get_co_exposure_profile(["Mercury", "Cobalt"])
        # May or may not have scenarios
        assert "metals" in profile

    def test_shared_transporters(self):
        profile = get_co_exposure_profile(["Lead", "Cadmium"])
        assert "shared_transporters" in profile


class TestGetExpandedMetalOSIntegration:
    def test_lead_integration(self):
        result = get_expanded_metal_os_integration("Lead")
        assert result["metal"] == "Lead"
        assert "ALAD" in result["primary_os_mechanism"]
        assert "recommended_markers" in result
        assert len(result["epigenetic_effects"]) > 0

    def test_mercury_integration(self):
        result = get_expanded_metal_os_integration("Mercury")
        assert result["metal"] == "Mercury"
        assert "thioredoxin" in result["primary_os_mechanism"].lower() or \
               "GSH" in result["primary_os_mechanism"]

    def test_unknown_metal(self):
        result = get_expanded_metal_os_integration("Unknown")
        assert "error" in result


class TestHalfLifeValues:
    """Verify realistic half-life values for each metal."""

    def test_lead_half_life(self):
        profile = EXPANDED_METALS["Lead"]
        # Lead has ~30 year half-life in bone
        assert profile.half_life_days > 10000  # > 27 years

    def test_mercury_half_life(self):
        profile = EXPANDED_METALS["Mercury"]
        # Methylmercury ~70 days
        assert 30 < profile.half_life_days < 200

    def test_cobalt_half_life(self):
        profile = EXPANDED_METALS["Cobalt"]
        # Cobalt ~5-15 days
        assert profile.half_life_days < 30

    def test_antimony_half_life(self):
        profile = EXPANDED_METALS["Antimony"]
        # Rapid excretion ~2 days
        assert profile.half_life_days < 10


class TestEpigeneticEffects:
    """Verify epigenetic effect annotations."""

    def test_lead_epigenetic(self):
        profile = EXPANDED_METALS["Lead"]
        assert len(profile.epigenetic_effects) > 0
        assert any("methylation" in e.lower() for e in profile.epigenetic_effects)

    def test_mercury_epigenetic(self):
        profile = EXPANDED_METALS["Mercury"]
        assert len(profile.epigenetic_effects) > 0

    def test_cobalt_epigenetic(self):
        profile = EXPANDED_METALS["Cobalt"]
        assert len(profile.epigenetic_effects) > 0
        assert any("HIF" in e for e in profile.epigenetic_effects)
