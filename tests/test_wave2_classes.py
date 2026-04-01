"""Tests for MetalloGraph.wave2_classes module."""

import pytest

from MetalloGraph.wave2_classes import (
    WAVE2_AUXILIARY_NODES,
    WAVE2_CARCINOGEN_NODES,
    WAVE2_CLASS_PROFILES,
    WAVE2_CROSS_REFERENCES,
    WAVE2_DNA_ADDUCT_NODES,
    WAVE2_EDGES,
    WAVE2_ENZYME_NODES,
    WAVE2_METABOLITE_NODES,
    WAVE2_PATHWAY_NODES,
    CarcinogenClassProfile,
    build_single_class_graph,
    build_wave2_class_graph,
    get_all_wave2_classes,
    get_class_profile,
    get_class_specific_nodes,
    merge_wave2_classes_into,
)
from MetalloGraph.models import Edge, EdgeType, KnowledgeGraph, Node, NodeType


# ── Profile Tests ─────────────────────────────────────────────────────────


class TestCarcinogenClassProfile:
    def test_profile_creation(self):
        p = CarcinogenClassProfile(
            class_id=99,
            class_name="Test",
            display_name="Test Class",
            carcinogens=["X"],
            key_enzymes=["Y"],
            cross_referenced_enzymes=[],
            target_organs=["liver"],
        )
        assert p.class_id == 99
        assert p.class_name == "Test"
        assert p.pmid_references == []

    def test_all_four_classes_present(self):
        assert len(WAVE2_CLASS_PROFILES) == 4
        expected = {"Aldehydes", "Dioxins_AhR", "Dietary_NNitroso", "Chlorinated_Solvents"}
        assert set(WAVE2_CLASS_PROFILES.keys()) == expected


class TestClassProfiles:
    def test_aldehydes_profile(self):
        p = WAVE2_CLASS_PROFILES["Aldehydes"]
        assert p.class_id == 11
        assert "Formaldehyde" in p.carcinogens
        assert "Acetaldehyde" in p.carcinogens
        assert "ALDH2" in p.key_enzymes

    def test_dioxins_profile(self):
        p = WAVE2_CLASS_PROFILES["Dioxins_AhR"]
        assert p.class_id == 12
        assert "TCDD" in p.carcinogens
        assert "CYP1A1" in p.cross_referenced_enzymes

    def test_nitrosamine_profile(self):
        p = WAVE2_CLASS_PROFILES["Dietary_NNitroso"]
        assert p.class_id == 13
        assert "NDMA" in p.carcinogens
        assert "CYP2E1" in p.cross_referenced_enzymes

    def test_chlorinated_profile(self):
        p = WAVE2_CLASS_PROFILES["Chlorinated_Solvents"]
        assert p.class_id == 14
        assert "TCE" in p.carcinogens
        assert "CCBL1" in p.key_enzymes
        assert "GSTT1" in p.cross_referenced_enzymes


# ── Node Definition Tests ─────────────────────────────────────────────────


class TestNodeDefinitions:
    def test_carcinogen_node_count(self):
        # Restored source payload: Formaldehyde, Acetaldehyde, TCDD, PCB_126,
        # NDMA, NDEA, TCE, PCE = 8 curated source carcinogen nodes
        assert len(WAVE2_CARCINOGEN_NODES) == 8

    def test_auxiliary_bridge_node_count(self):
        assert len(WAVE2_AUXILIARY_NODES) == 1
        assert WAVE2_AUXILIARY_NODES[0]["id"] == "Ethanol"

    def test_enzyme_node_count(self):
        # ALDH2, ADH1B, ADH1C, ADH5, FANCD2, AHR, ARNT, AHRR, CCBL1 = 9
        assert len(WAVE2_ENZYME_NODES) == 9

    def test_metabolite_node_count(self):
        # Restored source payload adds Methyldiazonium to the nitrosamine branch
        assert len(WAVE2_METABOLITE_NODES) == 9

    def test_dna_adduct_node_count(self):
        # N2_HOMedG, N2_ethylidene_dG, O6_methyl_dG, Renal_DNA_damage = 4
        assert len(WAVE2_DNA_ADDUCT_NODES) == 4

    def test_pathway_node_count(self):
        assert len(WAVE2_PATHWAY_NODES) == 4

    def test_edge_count(self):
        # Source payload parity: 13 Aldehydes + 10 Dioxins + 9 NNitroso + 11 Chlorinated = 43
        assert len(WAVE2_EDGES) == 43

    def test_all_nodes_have_class_name(self):
        all_nodes = (
            WAVE2_CARCINOGEN_NODES
            + WAVE2_ENZYME_NODES
            + WAVE2_METABOLITE_NODES
            + WAVE2_DNA_ADDUCT_NODES
            + WAVE2_PATHWAY_NODES
        )
        for node in all_nodes:
            assert "class_name" in node, f"Node {node['id']} missing class_name"

    def test_all_edges_have_class_name(self):
        for edge in WAVE2_EDGES:
            assert "class_name" in edge, f"Edge {edge['source']}->{edge['target']} missing class_name"

    def test_carcinogen_nodes_have_valid_types(self):
        for node in WAVE2_CARCINOGEN_NODES:
            assert node["type"] == "Carcinogen"

    def test_enzyme_nodes_have_valid_types(self):
        for node in WAVE2_ENZYME_NODES:
            assert node["type"] == "Enzyme"

    def test_edge_types_are_valid(self):
        valid_types = {et.value for et in EdgeType}
        for edge in WAVE2_EDGES:
            assert edge["type"] in valid_types, f"Invalid edge type: {edge['type']}"


# ── Build Graph Tests ─────────────────────────────────────────────────────


class TestBuildWave2ClassGraph:
    def test_returns_graph(self):
        kg = build_wave2_class_graph(include_core=False)
        assert isinstance(kg, KnowledgeGraph)

    def test_standalone_has_nodes(self):
        kg = build_wave2_class_graph(include_core=False)
        assert len(kg.nodes) > 0
        assert len(kg.edges) > 0

    def test_standalone_restores_source_payload_and_bridge(self):
        kg = build_wave2_class_graph(include_core=False)
        node_ids = {n.id for n in kg.nodes}
        assert "NDMA" in node_ids
        assert "Methyldiazonium" in node_ids
        assert "O6_methyl_dG" in node_ids
        assert "Ethanol" in node_ids

    def test_contains_carcinogen_nodes(self):
        kg = build_wave2_class_graph(include_core=False)
        carcinogen_ids = {n.id for n in kg.nodes if n.type == NodeType.CARCINOGEN}
        assert "Formaldehyde" in carcinogen_ids
        assert "TCDD" in carcinogen_ids
        assert "TCE" in carcinogen_ids
        assert "NDMA" in carcinogen_ids

    def test_contains_enzyme_nodes(self):
        kg = build_wave2_class_graph(include_core=False)
        enzyme_ids = {n.id for n in kg.nodes if n.type == NodeType.ENZYME}
        assert "ALDH2" in enzyme_ids
        assert "AHR" in enzyme_ids
        assert "CCBL1" in enzyme_ids

    def test_standalone_edges_resolve(self):
        kg = build_wave2_class_graph(include_core=False)
        node_ids = {n.id for n in kg.nodes}
        for edge in kg.edges:
            assert edge.source in node_ids, f"Dangling source: {edge.source}"
            assert edge.target in node_ids, f"Dangling target: {edge.target}"

    def test_standalone_includes_minimal_bridge_core_nodes(self):
        """Standalone mode should be self-contained without merging the full core graph."""
        kg = build_wave2_class_graph(include_core=False)
        node_ids = {n.id for n in kg.nodes}
        assert "CYP2E1" in node_ids
        assert "CYP1A1" in node_ids
        assert "MGMT" in node_ids
        assert "Ethanol" in node_ids
        assert len(kg.edges) == 43


# ── Merge Tests ───────────────────────────────────────────────────────────


class TestMergeWave2ClassesInto:
    def test_merge_into_empty(self):
        empty = KnowledgeGraph(nodes=[], edges=[])
        result = merge_wave2_classes_into(empty)
        assert len(result.nodes) > 0

    def test_merge_preserves_core_nodes(self):
        core_node = Node(id="CoreNode", label="Core", type=NodeType.GENE)
        core = KnowledgeGraph(nodes=[core_node], edges=[])
        result = merge_wave2_classes_into(core)
        result_ids = {n.id for n in result.nodes}
        assert "CoreNode" in result_ids
        assert "ALDH2" in result_ids

    def test_no_duplicate_nodes(self):
        """If core already has a node, wave2 should not duplicate it."""
        # Include enough cross-ref nodes so edges can resolve
        core_nodes = [
            Node(id="CYP2E1", label="CYP2E1", type=NodeType.ENZYME),
            Node(id="CYP2A6", label="CYP2A6", type=NodeType.ENZYME),
            Node(id="MGMT", label="MGMT", type=NodeType.ENZYME),
            Node(id="GSTT1", label="GSTT1", type=NodeType.ENZYME),
            Node(id="CYP1A1", label="CYP1A1", type=NodeType.ENZYME),
            Node(id="CYP1B1", label="CYP1B1", type=NodeType.ENZYME),
            Node(id="NDMA", label="NDMA", type=NodeType.CARCINOGEN),
            Node(id="Methyldiazonium", label="Methyldiazonium", type=NodeType.METABOLITE),
            Node(id="O6_methyl_dG", label="O6-methyl-dG", type=NodeType.DNA_ADDUCT),
        ]
        core = KnowledgeGraph(nodes=core_nodes, edges=[])
        result = merge_wave2_classes_into(core)
        cyp2e1_nodes = [n for n in result.nodes if n.id == "CYP2E1"]
        assert len(cyp2e1_nodes) == 1
        ndma_nodes = [n for n in result.nodes if n.id == "NDMA"]
        assert len(ndma_nodes) == 1
        methyldiazonium_nodes = [n for n in result.nodes if n.id == "Methyldiazonium"]
        assert len(methyldiazonium_nodes) == 1
        o6_nodes = [n for n in result.nodes if n.id == "O6_methyl_dG"]
        assert len(o6_nodes) == 1

    def test_no_duplicate_edges(self):
        result = merge_wave2_classes_into(KnowledgeGraph(nodes=[], edges=[]))
        edge_sigs = [(e.source, e.target, e.type.value) for e in result.edges]
        assert len(edge_sigs) == len(set(edge_sigs))

    def test_gstt1_bioactivation_edge_present(self):
        """GSTT1 should have an ACTIVATES edge for TCE (bioactivation, not detoxification)."""
        gstt1 = Node(id="GSTT1", label="GSTT1", type=NodeType.ENZYME)
        core = KnowledgeGraph(nodes=[gstt1], edges=[])
        result = merge_wave2_classes_into(core)
        gstt1_activates = [
            e for e in result.edges
            if e.source == "GSTT1" and e.type == EdgeType.ACTIVATES
        ]
        assert len(gstt1_activates) >= 1
        dcvg_edge = [e for e in gstt1_activates if e.target == "DCVG"]
        assert len(dcvg_edge) == 1
        assert "BIOACTIVATION" in dcvg_edge[0].evidence

    def test_cross_reference_edges_resolve(self):
        """Edges referencing cross-ref nodes should resolve when those nodes exist."""
        # Build core with cross-referenced nodes
        core_nodes = [
            Node(id="CYP2E1", label="CYP2E1", type=NodeType.ENZYME),
            Node(id="CYP2A6", label="CYP2A6", type=NodeType.ENZYME),
            Node(id="MGMT", label="MGMT", type=NodeType.ENZYME),
            Node(id="GSTT1", label="GSTT1", type=NodeType.ENZYME),
            Node(id="CYP1A1", label="CYP1A1", type=NodeType.ENZYME),
            Node(id="CYP1B1", label="CYP1B1", type=NodeType.ENZYME),
            Node(id="NDMA", label="NDMA", type=NodeType.CARCINOGEN),
            Node(id="Methyldiazonium", label="Methyldiazonium", type=NodeType.METABOLITE),
            Node(id="O6_methyl_dG", label="O6-methyl-dG", type=NodeType.DNA_ADDUCT),
        ]
        core = KnowledgeGraph(nodes=core_nodes, edges=[])
        result = merge_wave2_classes_into(core)
        node_ids = {n.id for n in result.nodes}
        for edge in result.edges:
            assert edge.source in node_ids, f"Dangling source: {edge.source}"
            assert edge.target in node_ids, f"Dangling target: {edge.target}"

    def test_nitrosamine_steps_are_preserved_when_core_has_shared_nodes(self):
        core_nodes = [
            Node(id="CYP2E1", label="CYP2E1", type=NodeType.ENZYME),
            Node(id="CYP2A6", label="CYP2A6", type=NodeType.ENZYME),
            Node(id="MGMT", label="MGMT", type=NodeType.ENZYME),
            Node(id="NDMA", label="NDMA", type=NodeType.CARCINOGEN),
            Node(id="Methyldiazonium", label="Methyldiazonium", type=NodeType.METABOLITE),
            Node(id="O6_methyl_dG", label="O6-methyl-dG", type=NodeType.DNA_ADDUCT),
        ]
        result = merge_wave2_classes_into(KnowledgeGraph(nodes=core_nodes, edges=[]))
        edge_sigs = {(e.source, e.target, e.type.value) for e in result.edges}
        assert ("NDMA", "Hydroxymethylnitrosamine", "ACTIVATES") in edge_sigs
        assert ("Hydroxymethylnitrosamine", "Methyldiazonium", "ACTIVATES") in edge_sigs
        assert ("Methyldiazonium", "O6_methyl_dG", "FORMS_ADDUCT") in edge_sigs


# ── Get Profile Tests ─────────────────────────────────────────────────────


class TestGetClassProfile:
    def test_get_aldehydes(self):
        p = get_class_profile("Aldehydes")
        assert p is not None
        assert p.class_name == "Aldehydes"

    def test_get_unknown_returns_none(self):
        assert get_class_profile("Nonexistent") is None


class TestGetAllWave2Classes:
    def test_returns_all(self):
        classes = get_all_wave2_classes()
        assert len(classes) == 4
        names = {c.class_name for c in classes}
        assert "Aldehydes" in names
        assert "Chlorinated_Solvents" in names


# ── Class-Specific Nodes Tests ────────────────────────────────────────────


class TestGetClassSpecificNodes:
    def test_aldehydes_specific(self):
        nodes, edges = get_class_specific_nodes("Aldehydes")
        node_ids = {n.id for n in nodes}
        assert "Ethanol" in node_ids
        assert "Formaldehyde" in node_ids
        assert "ALDH2" in node_ids
        assert "aldehyde_pathway" in node_ids
        assert len(edges) > 0

    def test_dioxins_specific(self):
        nodes, edges = get_class_specific_nodes("Dioxins_AhR")
        node_ids = {n.id for n in nodes}
        assert "TCDD" in node_ids
        assert "AHR" in node_ids
        assert "dioxin_pathway" in node_ids

    def test_chlorinated_specific(self):
        nodes, edges = get_class_specific_nodes("Chlorinated_Solvents")
        node_ids = {n.id for n in nodes}
        assert "TCE" in node_ids
        assert "CCBL1" in node_ids
        assert "chlorinated_pathway" in node_ids

    def test_nitrosamine_specific(self):
        nodes, edges = get_class_specific_nodes("Dietary_NNitroso")
        node_ids = {n.id for n in nodes}
        assert "NDMA" in node_ids
        assert "Methyldiazonium" in node_ids
        assert "NDEA" in node_ids
        assert "nitrosamine_pathway" in node_ids


# ── Single Class Graph Tests ──────────────────────────────────────────────


class TestBuildSingleClassGraph:
    def test_aldehydes_standalone(self):
        """Aldehydes has no cross-refs, so standalone should fully resolve."""
        kg = build_single_class_graph("Aldehydes", include_core=False)
        assert isinstance(kg, KnowledgeGraph)
        assert len(kg.nodes) > 0
        assert len(kg.edges) > 0

    def test_aldehydes_standalone_valid(self):
        kg = build_single_class_graph("Aldehydes", include_core=False)
        node_ids = {n.id for n in kg.nodes}
        for edge in kg.edges:
            assert edge.source in node_ids, f"Dangling source: {edge.source}"
            assert edge.target in node_ids, f"Dangling target: {edge.target}"

    def test_dioxins_standalone_has_nodes(self):
        """Dioxins standalone omits cross-ref edges but still has nodes."""
        kg = build_single_class_graph("Dioxins_AhR", include_core=False)
        assert isinstance(kg, KnowledgeGraph)
        node_ids = {n.id for n in kg.nodes}
        assert "TCDD" in node_ids
        assert "AHR" in node_ids

    def test_nitrosamine_standalone_has_nodes(self):
        kg = build_single_class_graph("Dietary_NNitroso", include_core=False)
        assert isinstance(kg, KnowledgeGraph)
        node_ids = {n.id for n in kg.nodes}
        assert "NDEA" in node_ids

    def test_chlorinated_standalone_has_nodes(self):
        kg = build_single_class_graph("Chlorinated_Solvents", include_core=False)
        assert isinstance(kg, KnowledgeGraph)
        node_ids = {n.id for n in kg.nodes}
        assert "TCE" in node_ids
        assert "CCBL1" in node_ids

    def test_single_class_with_core_only_merges_requested_class(self):
        kg = build_single_class_graph("Aldehydes", include_core=True)
        node_ids = {n.id for n in kg.nodes}
        assert "Formaldehyde" in node_ids
        assert "ALDH2" in node_ids
        assert "Ethanol" in node_ids
        assert "CCBL1" not in node_ids
        assert "TCE" not in node_ids
        assert "AHR" not in node_ids


# ── Cross-Reference Tests ─────────────────────────────────────────────────


class TestCrossReferences:
    def test_cross_references_defined_for_all_classes(self):
        for class_name in WAVE2_CLASS_PROFILES:
            assert class_name in WAVE2_CROSS_REFERENCES

    def test_dioxins_cross_refs(self):
        refs = WAVE2_CROSS_REFERENCES["Dioxins_AhR"]
        assert "CYP1A1" in refs
        assert "CYP1B1" in refs

    def test_chlorinated_cross_refs(self):
        refs = WAVE2_CROSS_REFERENCES["Chlorinated_Solvents"]
        assert "CYP2E1" in refs
        assert "GSTT1" in refs

    def test_nitrosamine_cross_refs(self):
        refs = WAVE2_CROSS_REFERENCES["Dietary_NNitroso"]
        assert "CYP2E1" in refs
        assert "MGMT" in refs


# ── Edge Detail Tests ─────────────────────────────────────────────────────


class TestEdgeDetails:
    def test_edges_per_class(self):
        class_edge_counts = {}
        for edge in WAVE2_EDGES:
            cn = edge["class_name"]
            class_edge_counts[cn] = class_edge_counts.get(cn, 0) + 1
        assert class_edge_counts["Aldehydes"] == 13
        assert class_edge_counts["Dioxins_AhR"] == 10
        assert class_edge_counts["Dietary_NNitroso"] == 9
        assert class_edge_counts["Chlorinated_Solvents"] == 11

    def test_aldehyde_detoxification_edges(self):
        detox = [e for e in WAVE2_EDGES if e["type"] == "DETOXIFIES" and e["class_name"] == "Aldehydes"]
        sources = {e["source"] for e in detox}
        assert "ALDH2" in sources
        assert "ADH5" in sources

    def test_dioxin_induction_edges(self):
        induces = [e for e in WAVE2_EDGES if e["type"] == "INDUCES" and e["class_name"] == "Dioxins_AhR"]
        targets = {e["target"] for e in induces}
        assert "CYP1A1" in targets
        assert "CYP1B1" in targets

    def test_dioxin_inhibition_edge(self):
        inhibits = [e for e in WAVE2_EDGES if e["type"] == "INHIBITS" and e["class_name"] == "Dioxins_AhR"]
        assert len(inhibits) == 1
        assert inhibits[0]["source"] == "AHRR"
        assert inhibits[0]["target"] == "AHR"
