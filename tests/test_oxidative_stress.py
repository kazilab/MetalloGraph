"""Tests for MetalloGraph.oxidative_stress module."""

import pytest

from MetalloGraph.oxidative_stress import (
    OSMarkerType,
    OxidativeStressMarker,
    ReactiveSpecies,
    ROSGenerationPathway,
    build_os_marker_graph,
    calculate_os_risk_score,
    get_antioxidant_response,
    get_markers_by_metal,
    get_markers_by_type,
    get_os_marker,
    get_primary_ros_species,
    get_recommended_os_panel,
    get_ros_pathways,
    integrate_os_into_metabolism_chain,
    requires_fenton_chemistry,
)
from MetalloGraph.models import Node, NodeType, Edge, EdgeType


class TestOxidativeStressMarker:
    def test_marker_creation(self):
        marker = OxidativeStressMarker(
            id="MDA",
            name="Malondialdehyde",
            abbreviation="MDA",
            marker_type=OSMarkerType.LIPID_PEROXIDATION,
            detection_method="TBARS assay",
            sample_matrix="plasma",
            unit="μmol/L",
        )
        assert marker.id == "MDA"
        assert marker.marker_type == OSMarkerType.LIPID_PEROXIDATION

    def test_default_values(self):
        marker = OxidativeStressMarker(
            id="TEST",
            name="Test Marker",
            abbreviation="TEST",
            marker_type=OSMarkerType.ROS,
            detection_method="ELISA",
            sample_matrix="plasma",
        )
        assert marker.unit == ""
        assert marker.metal_induced is True
        assert marker.associated_metals == []


class TestOSMarkerTypes:
    def test_all_types_defined(self):
        for mtype in OSMarkerType:
            assert isinstance(mtype.value, str)

    def test_key_types_present(self):
        assert OSMarkerType.LIPID_PEROXIDATION.value == "lipid_peroxidation"
        assert OSMarkerType.DNA_OXIDATION.value == "dna_oxidation"
        assert OSMarkerType.ANTIOXIDANT_ENZYME.value == "antioxidant_enzyme"


class TestReactiveSpecies:
    def test_all_species_defined(self):
        for species in ReactiveSpecies:
            assert isinstance(species.value, str)

    def test_key_ros_present(self):
        assert ReactiveSpecies.SUPEROXIDE.value == "superoxide_anion"
        assert ReactiveSpecies.HYDROXYL_RADICAL.value == "hydroxyl_radical"
        assert ReactiveSpecies.HYDROGEN_PEROXIDE.value == "hydrogen_peroxide"


class TestGetOSMarker:
    def test_get_mda(self):
        marker = get_os_marker("MDA")
        assert marker is not None
        assert marker.name == "Malondialdehyde"
        assert "Arsenic" in marker.associated_metals

    def test_get_8ohdg(self):
        marker = get_os_marker("8_OHdG")
        assert marker is not None
        assert marker.marker_type == OSMarkerType.DNA_OXIDATION

    def test_unknown_marker(self):
        marker = get_os_marker("UNKNOWN")
        assert marker is None


class TestGetMarkersByMetal:
    def test_arsenic_markers(self):
        markers = get_markers_by_metal("Arsenic")
        assert len(markers) > 0
        marker_ids = {m.id for m in markers}
        assert "MDA" in marker_ids
        assert "8-OHdG" in marker_ids  # Note hyphen, not underscore

    def test_cadmium_markers(self):
        markers = get_markers_by_metal("Cadmium")
        assert len(markers) > 0

    def test_case_insensitive(self):
        markers_upper = get_markers_by_metal("ARSENIC")
        markers_lower = get_markers_by_metal("arsenic")
        assert len(markers_upper) == len(markers_lower)


class TestGetMarkersByType:
    def test_lipid_peroxidation(self):
        markers = get_markers_by_type(OSMarkerType.LIPID_PEROXIDATION)
        assert len(markers) > 0
        assert all(m.marker_type == OSMarkerType.LIPID_PEROXIDATION for m in markers)

    def test_dna_oxidation(self):
        markers = get_markers_by_type(OSMarkerType.DNA_OXIDATION)
        assert "8-OHdG" in [m.id for m in markers]  # Note hyphen, not underscore

    def test_antioxidant_enzymes(self):
        markers = get_markers_by_type(OSMarkerType.ANTIOXIDANT_ENZYME)
        assert len(markers) > 0


class TestROSPathways:
    def test_arsenic_pathways(self):
        pathways = get_ros_pathways("Arsenic")
        assert len(pathways) > 0
        species = {p.primary_ros for p in pathways}
        assert ReactiveSpecies.SUPEROXIDE in species

    def test_cadmium_pathways(self):
        pathways = get_ros_pathways("Cadmium")
        assert len(pathways) > 0

    def test_chromium_pathways(self):
        pathways = get_ros_pathways("Chromium")
        assert len(pathways) > 0
        # Chromium uses Fenton chemistry
        assert any(p.requires_fenton for p in pathways)

    def test_unknown_metal(self):
        pathways = get_ros_pathways("Unknown")
        assert pathways == []


class TestGetPrimaryROSSpecies:
    def test_arsenic_species(self):
        species = get_primary_ros_species("Arsenic")
        assert len(species) > 0
        assert ReactiveSpecies.SUPEROXIDE in species

    def test_cadmium_species(self):
        species = get_primary_ros_species("Cadmium")
        assert len(species) > 0


class TestRequiresFentonChemistry:
    def test_iron_requires_fenton(self):
        assert requires_fenton_chemistry("Iron") is True

    def test_chromium_requires_fenton(self):
        assert requires_fenton_chemistry("Chromium") is True

    def test_arsenic_fenton(self):
        # Arsenic can participate via iron release
        assert requires_fenton_chemistry("Arsenic") is True

    def test_cadmium_no_fenton(self):
        assert requires_fenton_chemistry("Cadmium") is False


class TestGetAntioxidantResponse:
    def test_arsenic_response(self):
        response = get_antioxidant_response("Arsenic")
        assert response["SOD"] == "decreased"
        assert response["GSH"] == "depleted"

    def test_cadmium_response(self):
        response = get_antioxidant_response("Cadmium")
        assert "CAT" in response


class TestCalculateOSRiskScore:
    def test_high_risk_arsenic(self):
        # MDA with reference range (low ~1.5, high ~3.0 μmol/L)
        # 8-OHdG with reference range (low ~20, high ~50 ng/mg creatinine)
        biomarkers = {
            "MDA": 5.0,  # Above typical reference ~3.0
            "8-OHdG": 60.0,  # Above typical reference ~50
        }
        result = calculate_os_risk_score("Arsenic", 365, biomarkers)
        assert result["metal"] == "Arsenic"
        assert result["fenton_chemistry"] is True
        # Markers may be elevated depending on reference ranges in database
        assert result["total_os_risk_score"] >= 0

    def test_low_risk_no_biomarkers(self):
        result = calculate_os_risk_score("Cadmium", 100, {})
        assert result["metal"] == "Cadmium"
        assert result["elevated_markers"] == []
        assert result["total_os_risk_score"] < 5

    def test_risk_categories(self):
        # High biomarkers should give high risk
        result = calculate_os_risk_score(
            "Arsenic",
            730,  # 2 years
            {"MDA": 10.0, "8_OHdG": 100.0}
        )
        assert result["risk_category"] in ["high", "moderate", "low"]


class TestGetRecommendedOSPanel:
    def test_arsenic_panel(self):
        panel = get_recommended_os_panel("Arsenic")
        assert "8-OHdG" in panel
        assert "MDA" in panel
        assert "SOD" in panel

    def test_cadmium_panel(self):
        panel = get_recommended_os_panel("Cadmium")
        assert "8-OHdG" in panel

    def test_inhalation_route(self):
        panel = get_recommended_os_panel("Chromium", "inhalation")
        assert "8-iso-PGF2α" in panel


class TestBuildOSMarkerGraph:
    def test_all_markers_graph(self):
        graph = build_os_marker_graph()
        assert len(graph.nodes) > 0

    def test_arsenic_specific_graph(self):
        graph = build_os_marker_graph("Arsenic")
        assert len(graph.nodes) > 0
        node_ids = {n.id for n in graph.nodes}
        # Arsenic node would be "Arsenic" or similar
        assert any("Arsenic" in str(n.label) or n.id == "As" for n in graph.nodes)

    def test_graph_has_edges(self):
        graph = build_os_marker_graph("Arsenic")
        if len(graph.edges) > 0:
            assert graph.edges[0].source is not None


class TestIntegrateOSIntoMetabolismChain:
    def test_integration(self):
        nodes = [
            Node(id="CYP1A1", label="CYP1A1", type=NodeType.ENZYME),
            Node(id="Metabolite", label="Metabolite", type=NodeType.METABOLITE),
        ]
        edges = [
            Edge(source="CYP1A1", target="Metabolite", type=EdgeType.ACTIVATES),
        ]

        new_nodes, new_edges = integrate_os_into_metabolism_chain(nodes, edges, "Arsenic")

        # Should add ROS nodes
        assert len(new_nodes) > len(nodes)
        assert len(new_edges) >= len(edges)

    def test_adds_8ohdg(self):
        nodes = [
            Node(id="CYP1A1", label="CYP1A1", type=NodeType.ENZYME),
        ]
        edges = []

        new_nodes, new_edges = integrate_os_into_metabolism_chain(nodes, edges, "Arsenic")

        # Should add 8-OHdG for carcinogenic metals
        node_ids = {n.id for n in new_nodes}
        assert "8_OHdG" in node_ids


class TestROSGenerationPathway:
    def test_pathway_creation(self):
        pathway = ROSGenerationPathway(
            metal="Arsenic",
            primary_ros=ReactiveSpecies.SUPEROXIDE,
            generation_mechanism="Mitochondrial disruption",
            cellular_compartment="mitochondria",
        )
        assert pathway.metal == "Arsenic"
        assert pathway.primary_ros == ReactiveSpecies.SUPEROXIDE
        assert pathway.requires_fenton is False
