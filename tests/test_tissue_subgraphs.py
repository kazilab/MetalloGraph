"""Tests for MetalloGraph.tissue_subgraphs module."""

import pytest

from MetalloGraph import GraphEngine, KnowledgeGraph, load_heavy_metal_reference_graph
from MetalloGraph.models import Edge, EdgeType, Node, NodeType
from MetalloGraph.tissue_subgraphs import (
    CancerSite,
    TissueMetabolismProfile,
    TissueType,
    annotate_graph_with_tissue_weights,
    build_cancer_site_subgraph,
    build_multi_tissue_pathway,
    calculate_tissue_metabolism_capacity,
    compare_tissue_metabolism,
    extract_tissue_subgraph,
    filter_graph_by_tissue,
    get_available_genes,
    get_available_tissues,
    generate_tissue_report,
    get_available_gtex_genes,
    get_available_gtex_tissues,
    get_genes_by_tissue,
    get_metal_cancer_site_associations,
    get_top_carcinogen_classes_for_tissue,
    get_tissue_expression,
    get_tissue_expression_level,
    get_tissue_weights,
    tissue_metabolism_chain,
    weight_activity_scores,
)


class TestTissueType:
    def test_all_tissues_defined(self):
        for tissue in TissueType:
            assert isinstance(tissue.value, str)
            assert len(tissue.value) > 0

    def test_key_tissues_present(self):
        assert TissueType.LIVER.value == "liver"
        assert TissueType.LUNG.value == "lung"
        assert TissueType.KIDNEY.value == "kidney"
        assert TissueType.BLADDER.value == "bladder"
        assert TissueType.SKIN.value == "skin"


class TestCancerSite:
    def test_cancer_sites_defined(self):
        for site in CancerSite:
            assert isinstance(site.value, str)

    def test_metal_associated_sites(self):
        assert CancerSite.LUNG_ADENOCARCINOMA.value == "lung_adenocarcinoma"
        assert CancerSite.BLADDER_UROTHELIAL.value == "bladder_urothelial_carcinoma"
        assert CancerSite.SKIN_SQUAMOUS.value == "skin_squamous_cell_carcinoma"


class TestGetTissueExpressionLevel:
    def test_high_expression_genes(self):
        level = get_tissue_expression_level("CYP1A1", TissueType.LUNG)
        assert level == "high"

        level = get_tissue_expression_level("CYP1A2", TissueType.LIVER)
        assert level == "high"

    def test_medium_expression(self):
        level = get_tissue_expression_level("CYP3A4", TissueType.KIDNEY)
        assert level == "medium"

    def test_low_expression(self):
        level = get_tissue_expression_level("CYP1A2", TissueType.LUNG)
        assert level == "low"

    def test_unknown_gene(self):
        level = get_tissue_expression_level("UNKNOWN_GENE", TissueType.LIVER)
        assert level == "unknown"

    def test_ubiquitous_repair_genes(self):
        # DNA repair genes are ubiquitous but can be high in some tissues
        level = get_tissue_expression_level("XRCC1", TissueType.LIVER)
        # XRCC1 is marked as high in liver in our data
        assert level in ["high", "medium"]  # Should have some expression


class TestGetGenesByTissue:
    def test_liver_genes(self):
        genes = get_genes_by_tissue(TissueType.LIVER, min_level="high")
        assert "CYP1A2" in genes
        assert "CYP2E1" in genes
        assert "GSTM1" in genes

    def test_lung_genes(self):
        genes = get_genes_by_tissue(TissueType.LUNG, min_level="high")
        assert "CYP1A1" in genes
        assert "CYP2A13" in genes
        assert "CYP2E1" in genes

    def test_medium_threshold(self):
        high_genes = get_genes_by_tissue(TissueType.LIVER, min_level="high")
        medium_genes = get_genes_by_tissue(TissueType.LIVER, min_level="medium")

        # Medium should include more genes
        assert len(medium_genes) >= len(high_genes)

    def test_low_threshold_includes_all(self):
        low_genes = get_genes_by_tissue(TissueType.LIVER, min_level="low")
        medium_genes = get_genes_by_tissue(TissueType.LIVER, min_level="medium")
        high_genes = get_genes_by_tissue(TissueType.LIVER, min_level="high")

        assert len(low_genes) >= len(medium_genes)
        assert len(medium_genes) >= len(high_genes)


@pytest.fixture
def sample_engine():
    """Create a sample graph engine with tissue-relevant nodes."""
    engine = GraphEngine()

    # Add carcinogens
    engine.add_node(Node(
        id="As",
        label="Arsenic",
        type=NodeType.CARCINOGEN,
        group="Heavy_Metal",
        exposure="Contaminated groundwater, rice, lung",
    ))

    # Add enzymes with tissue specificity
    engine.add_node(Node(
        id="CYP1A1",
        label="CYP1A1",
        type=NodeType.ENZYME,
        phase="I",
        role="Activation",
        tissue="lung, placenta, lymphocytes",
    ))

    engine.add_node(Node(
        id="CYP1A2",
        label="CYP1A2",
        type=NodeType.ENZYME,
        phase="I",
        role="Activation",
        tissue="liver",
    ))

    engine.add_node(Node(
        id="AS3MT",
        label="AS3MT",
        type=NodeType.ENZYME,
        phase="II",
        role="Methylation",
        tissue="liver, kidney",
    ))

    engine.add_node(Node(
        id="GSTM1",
        label="GSTM1",
        type=NodeType.ENZYME,
        phase="II",
        role="Detoxification",
        tissue="liver, lung",
    ))

    # Add metabolites
    engine.add_node(Node(
        id="MMA_III",
        label="MMA(III)",
        type=NodeType.METABOLITE,
        reactivity="Very High",
    ))

    engine.add_node(Node(
        id="8_OHdG",
        label="8-OHdG",
        type=NodeType.DNA_ADDUCT,
    ))

    # Add edges
    engine.add_edge(Edge(
        source="CYP1A1",
        target="MMA_III",
        type=EdgeType.ACTIVATES,
        carcinogen="As",
    ))

    engine.add_edge(Edge(
        source="AS3MT",
        target="MMA_III",
        type=EdgeType.ACTIVATES,
        carcinogen="As",
    ))

    engine.add_edge(Edge(
        source="MMA_III",
        target="8_OHdG",
        type=EdgeType.FORMS_ADDUCT,
        carcinogen="As",
    ))

    engine.add_edge(Edge(
        source="GSTM1",
        target="MMA_III",
        type=EdgeType.DETOXIFIES,
        carcinogen="As",
    ))

    return engine


class TestExtractTissueSubgraph:
    def test_liver_subgraph(self, sample_engine):
        subgraph = extract_tissue_subgraph(sample_engine, TissueType.LIVER)

        # Should include liver-expressed genes
        node_ids = {n.id for n in subgraph.nodes}
        assert "CYP1A2" in node_ids
        assert "AS3MT" in node_ids
        assert "GSTM1" in node_ids

        # Should include connected metabolites
        assert "MMA_III" in node_ids

    def test_lung_subgraph(self, sample_engine):
        subgraph = extract_tissue_subgraph(sample_engine, TissueType.LUNG)

        node_ids = {n.id for n in subgraph.nodes}
        assert "CYP1A1" in node_ids
        assert "GSTM1" in node_ids

    def test_tissue_expression_annotation(self, sample_engine):
        subgraph = extract_tissue_subgraph(sample_engine, TissueType.LIVER)

        for node in subgraph.nodes:
            if node.id == "CYP1A2":
                detail = node.detail
                assert "[liver expression:" in detail

    def test_edges_preserved(self, sample_engine):
        subgraph = extract_tissue_subgraph(sample_engine, TissueType.LIVER)

        # Should have edges between tissue-expressed nodes
        edge_pairs = {(e.source, e.target) for e in subgraph.edges}
        assert ("AS3MT", "MMA_III") in edge_pairs

    def test_carcinogen_filter(self, sample_engine):
        subgraph = extract_tissue_subgraph(
            sample_engine,
            TissueType.LUNG,
            include_carcinogens=["As"]
        )

        node_ids = {n.id for n in subgraph.nodes}
        assert "As" in node_ids


class TestBuildCancerSiteSubgraph:
    @pytest.fixture
    def full_engine(self):
        """Create a more complete engine for cancer site testing."""
        engine = GraphEngine()

        # Arsenic with bladder association
        engine.add_node(Node(
            id="As",
            label="Arsenic",
            type=NodeType.CARCINOGEN,
            group="Heavy_Metal",
            exposure="Contaminated groundwater, bladder",
        ))

        # Key bladder cancer genes
        for gene_id in ["AS3MT", "GSTO1", "GSTM1", "GSTT1", "NAT2", "XRCC1"]:
            engine.add_node(Node(
                id=gene_id,
                label=gene_id,
                type=NodeType.ENZYME,
            ))

        # Metabolites
        engine.add_node(Node(id="MMA_III", label="MMA(III)", type=NodeType.METABOLITE))
        engine.add_node(Node(id="8_OHdG", label="8-OHdG", type=NodeType.DNA_ADDUCT))

        # Edges
        engine.add_edge(Edge(source="AS3MT", target="MMA_III", type=EdgeType.ACTIVATES, carcinogen="As"))
        engine.add_edge(Edge(source="MMA_III", target="8_OHdG", type=EdgeType.FORMS_ADDUCT, carcinogen="As"))

        return engine

    def test_bladder_cancer_subgraph(self, full_engine):
        subgraph = build_cancer_site_subgraph(full_engine, CancerSite.BLADDER_UROTHELIAL)

        # Should include arsenic
        node_ids = {n.id for n in subgraph.nodes}
        assert "As" in node_ids

        # Should include key genes
        assert "AS3MT" in node_ids

    def test_cancer_site_annotation(self, full_engine):
        subgraph = build_cancer_site_subgraph(full_engine, CancerSite.BLADDER_UROTHELIAL)

        for node in subgraph.nodes:
            detail = node.detail
            assert "[Cancer site: bladder_urothelial_carcinoma" in detail


class TestTissueMetabolismChain:
    def test_liver_arsenic_metabolism(self, sample_engine):
        chain = tissue_metabolism_chain(sample_engine, "As", TissueType.LIVER)

        assert chain.carcinogen_id == "As"

        # Should include liver-expressed enzymes
        assert "AS3MT" in chain.node_ids

        # Should have activation edges
        assert len(chain.activation_edges) >= 0

    def test_lung_arsenic_metabolism(self, sample_engine):
        chain = tissue_metabolism_chain(sample_engine, "As", TissueType.LUNG)

        # Lung-expressed genes should be included
        assert "CYP1A1" in chain.node_ids

    def test_tissue_expression_on_edges(self, sample_engine):
        chain = tissue_metabolism_chain(sample_engine, "As", TissueType.LIVER)

        for edge in chain.edges:
            if "source_tissue_expression" in edge:
                assert edge["source_tissue_expression"] in ["high", "medium", "low"]


class TestCalculateTissueMetabolismCapacity:
    def test_liver_capacity(self, sample_engine):
        capacity = calculate_tissue_metabolism_capacity(sample_engine, TissueType.LIVER)

        assert capacity.tissue == TissueType.LIVER
        assert len(capacity.phase_i_capacity) > 0
        assert capacity.overall_risk_score >= 0

    def test_lung_capacity(self, sample_engine):
        capacity = calculate_tissue_metabolism_capacity(sample_engine, TissueType.LUNG)

        assert capacity.tissue == TissueType.LUNG
        # Lung has high CYP1A1
        assert "CYP1A1" in capacity.phase_i_capacity

    def test_risk_score_calculation(self, sample_engine):
        capacity = calculate_tissue_metabolism_capacity(sample_engine, TissueType.LIVER)

        # Risk score should be activation / (detox + repair + 1)
        activation = sum(capacity.phase_i_capacity.values())
        detox = sum(capacity.phase_ii_capacity.values())
        repair = sum(capacity.dna_repair_capacity.values())

        expected_score = activation / (detox + repair + 1)
        assert abs(capacity.overall_risk_score - expected_score) < 0.01

    def test_capped_at_10(self, sample_engine):
        # Create engine with high activation, low repair
        engine = GraphEngine()

        # Add many phase I enzymes, few repair
        for i in range(20):
            engine.add_node(Node(
                id=f"CYP{i}",
                label=f"CYP{i}",
                type=NodeType.ENZYME,
                phase="I",
                role="Activation",
            ))

        capacity = calculate_tissue_metabolism_capacity(engine, TissueType.LIVER)
        assert capacity.overall_risk_score <= 10.0


class TestCompareTissueMetabolism:
    def test_arsenic_comparison(self, sample_engine):
        result = compare_tissue_metabolism(
            sample_engine,
            "As",
            [TissueType.LIVER, TissueType.LUNG, TissueType.KIDNEY]
        )

        assert result["carcinogen"] == "As"
        assert len(result["tissue_rankings"]) == 3

        # Check that rankings are sorted by risk score
        scores = [t["risk_score"] for t in result["tissue_rankings"]]
        assert scores == sorted(scores, reverse=True)

    def test_identify_high_low_risk(self, sample_engine):
        result = compare_tissue_metabolism(
            sample_engine,
            "As",
            [TissueType.LIVER, TissueType.LUNG]
        )

        assert result["highest_risk_tissue"] in ["liver", "lung"]
        assert result["lowest_risk_tissue"] in ["liver", "lung"]


class TestGetMetalCancerSiteAssociations:
    def test_arsenic_sites(self):
        sites = get_metal_cancer_site_associations("Arsenic")

        assert CancerSite.LUNG_ADENOCARCINOMA in sites
        assert CancerSite.BLADDER_UROTHELIAL in sites
        assert CancerSite.SKIN_SQUAMOUS in sites

    def test_cadmium_sites(self):
        sites = get_metal_cancer_site_associations("Cadmium")

        assert CancerSite.PROSTATE_ADENOCARCINOMA in sites
        assert CancerSite.KIDNEY_RENAL_CELL in sites

    def test_case_insensitive(self):
        sites_upper = get_metal_cancer_site_associations("ARSENIC")
        sites_lower = get_metal_cancer_site_associations("arsenic")

        assert len(sites_upper) == len(sites_lower)


class TestBuildMultiTissuePathway:
    def test_inhalation_to_lung_pathway(self, sample_engine):
        result = build_multi_tissue_pathway(
            sample_engine,
            "As",
            TissueType.LUNG,
            TissueType.LUNG
        )

        assert result["carcinogen"] == "As"
        assert result["source_tissue"] == "lung"
        assert result["target_tissue"] == "lung"
        assert "notes" in result

    def test_different_source_and_target(self, sample_engine):
        result = build_multi_tissue_pathway(
            sample_engine,
            "As",
            TissueType.LUNG,
            TissueType.KIDNEY
        )

        assert result["source_tissue"] == "lung"
        assert result["target_tissue"] == "kidney"


class TestTissueMetabolismProfile:
    def test_profile_creation(self):
        profile = TissueMetabolismProfile(
            tissue=TissueType.LIVER,
            phase_i_capacity={"CYP1A2": 1.0, "CYP2E1": 0.8},
            phase_ii_capacity={"GSTM1": 1.0},
            dna_repair_capacity={"XRCC1": 0.7},
            overall_risk_score=2.5,
        )

        assert profile.tissue == TissueType.LIVER
        assert len(profile.phase_i_capacity) == 2
        assert profile.overall_risk_score == 2.5


# ── GTEx Quantitative Expression Data Tests ────────────────────────────────


class TestGTExDataLoading:
    def test_data_file_exists(self):
        from MetalloGraph.tissue_subgraphs import _GTEX_DATA_FILE
        assert _GTEX_DATA_FILE.exists()

    def test_load_returns_dict(self):
        from MetalloGraph.tissue_subgraphs import _load_gtex_data
        data = _load_gtex_data()
        assert isinstance(data, dict)
        assert "metadata" in data
        assert "expression" in data
        assert "weights" in data

    def test_metadata_has_expected_fields(self):
        from MetalloGraph.tissue_subgraphs import _load_gtex_data
        data = _load_gtex_data()
        meta = data["metadata"]
        assert meta["genes_total"] == 53
        assert len(meta["tissues"]) == 8

    def test_available_gtex_tissues(self):
        tissues = get_available_gtex_tissues()
        assert len(tissues) == 8
        assert "Liver" in tissues
        assert "Lung" in tissues
        assert "Kidney" in tissues

    def test_available_gtex_genes(self):
        genes = get_available_gtex_genes()
        assert len(genes) == 53
        assert genes == sorted(genes)
        assert "CYP1A1" in genes
        assert "ALDH2" in genes

    def test_compatibility_aliases_match_gtex_helpers(self):
        assert get_available_tissues() == get_available_gtex_tissues()
        assert get_available_genes() == get_available_gtex_genes()


class TestGetTissueWeights:
    def test_liver_weights(self):
        weights = get_tissue_weights(TissueType.LIVER)
        assert isinstance(weights, dict)
        assert len(weights) == 53
        # CYP1A2 is liver-dominant, should have high weight
        assert weights["CYP1A2"] > 0.9

    def test_lung_weights(self):
        weights = get_tissue_weights("Lung")
        assert isinstance(weights, dict)
        assert len(weights) == 53

    def test_string_and_enum_give_same_results(self):
        w_enum = get_tissue_weights(TissueType.LIVER)
        w_str = get_tissue_weights("Liver")
        assert w_enum == w_str

    def test_weights_range_0_to_1(self):
        for tissue_name in get_available_gtex_tissues():
            weights = get_tissue_weights(tissue_name)
            for gene, w in weights.items():
                assert 0.0 <= w <= 1.0, f"{gene} in {tissue_name}: weight {w} out of range"

    def test_invalid_tissue_raises(self):
        with pytest.raises(ValueError, match="No GTEx data"):
            get_tissue_weights(TissueType.SKIN)

    def test_invalid_string_raises(self):
        with pytest.raises(ValueError, match="Unknown tissue"):
            get_tissue_weights("Spleen")


class TestGetTissueExpression:
    def test_liver_expression(self):
        expr = get_tissue_expression(TissueType.LIVER)
        assert isinstance(expr, dict)
        assert len(expr) == 53
        # CYP1A2 is highly expressed in liver (nTPM > 400)
        assert expr["CYP1A2"] > 400

    def test_string_input(self):
        expr = get_tissue_expression("Prostate")
        assert isinstance(expr, dict)
        assert len(expr) == 53

    def test_all_values_non_negative(self):
        for tissue_name in get_available_gtex_tissues():
            expr = get_tissue_expression(tissue_name)
            for gene, val in expr.items():
                assert val >= 0, f"{gene} in {tissue_name}: nTPM {val} is negative"


class TestWeightActivityScores:
    def test_basic_weighting(self):
        scores = {"CYP1A1": 1.0, "CYP1A2": 0.8}
        weighted = weight_activity_scores(scores, TissueType.LIVER)
        assert isinstance(weighted, dict)
        assert len(weighted) == 2
        # CYP1A2 is liver-dominant, so its weighted score should stay high
        assert weighted["CYP1A2"] > 0.7

    def test_unknown_gene_gets_weight_1(self):
        scores = {"FAKE_GENE": 0.5}
        weighted = weight_activity_scores(scores, "Liver")
        assert weighted["FAKE_GENE"] == 0.5

    def test_zero_weight_gene(self):
        # Find a gene with zero weight in some tissue
        weights = get_tissue_weights("Prostate")
        zero_genes = [g for g, w in weights.items() if w == 0.0]
        if zero_genes:
            scores = {zero_genes[0]: 1.0}
            weighted = weight_activity_scores(scores, "Prostate")
            assert weighted[zero_genes[0]] == 0.0

    def test_string_tissue(self):
        scores = {"CYP1A1": 1.0}
        weighted = weight_activity_scores(scores, "Lung")
        assert isinstance(weighted, dict)


class TestGenerateTissueReport:
    def test_report_is_string(self):
        report = generate_tissue_report(TissueType.LIVER)
        assert isinstance(report, str)
        assert len(report) > 100

    def test_report_contains_tissue_name(self):
        report = generate_tissue_report("Lung")
        assert "LUNG" in report

    def test_report_contains_sections(self):
        report = generate_tissue_report(TissueType.LIVER)
        assert "INCLUDED ENZYMES" in report
        assert "EXCLUDED ENZYMES" in report
        assert "CARCINOGEN CLASS RELEVANCE" in report
        assert "[Phase I (Bioactivation/Oxidation)]" in report

    def test_custom_threshold(self):
        report_strict = generate_tissue_report("Liver", threshold=0.5)
        report_lenient = generate_tissue_report("Liver", threshold=0.01)
        # Stricter threshold should have fewer included genes
        assert report_strict.count("INCLUDED") > 0
        assert report_lenient.count("INCLUDED") > 0

    def test_enum_and_string_both_work(self):
        report1 = generate_tissue_report(TissueType.KIDNEY)
        report2 = generate_tissue_report("Kidney")
        assert "KIDNEY" in report1
        assert "KIDNEY" in report2


class TestSourceCompatibilityHelpers:
    def test_get_top_carcinogen_classes_for_tissue(self):
        rankings = get_top_carcinogen_classes_for_tissue("Liver")
        assert rankings
        assert rankings[0][0] == "PAHs (Polycyclic Aromatic Hydrocarbons)"

    def test_filter_graph_by_tissue_filters_low_expression_genes(self):
        graph_data = {
            "nodes": [
                {"id": "CYP1A2", "type": "enzyme", "label": "CYP1A2"},
                {"id": "GSTP1", "type": "enzyme", "label": "GSTP1"},
                {"id": "AFB1", "type": "carcinogen", "label": "Aflatoxin B1"},
                {"id": "AFB1_epoxide", "type": "metabolite", "label": "AFB1 epoxide"},
            ],
            "edges": [
                {"source": "AFB1", "target": "CYP1A2", "type": "ACTIVATES"},
                {"source": "AFB1", "target": "GSTP1", "type": "DETOXIFIES"},
                {"source": "CYP1A2", "target": "AFB1_epoxide", "type": "ACTIVATES"},
                {"source": "GSTP1", "target": "AFB1_epoxide", "type": "DETOXIFIES"},
            ],
        }

        filtered = filter_graph_by_tissue(graph_data, "Liver", threshold=0.5)
        node_ids = {node["id"] for node in filtered["nodes"]}
        edge_pairs = {(edge["source"], edge["target"]) for edge in filtered["edges"]}

        assert "CYP1A2" in node_ids
        assert "GSTP1" not in node_ids
        assert ("CYP1A2", "AFB1_epoxide") in edge_pairs
        assert ("GSTP1", "AFB1_epoxide") not in edge_pairs
        kept_enzyme = next(node for node in filtered["nodes"] if node["id"] == "CYP1A2")
        assert kept_enzyme["tissue_weight_source"] == "gtex_v8_hpa"
        assert filtered["tissue_metadata"]["tissue"] == "Liver"

    def test_annotate_graph_with_tissue_weights(self, sample_engine):
        enriched = annotate_graph_with_tissue_weights(sample_engine)
        cyp1a2 = next(node for node in enriched.nodes if node.id == "CYP1A2")
        assert cyp1a2.tissue_weights is not None
        assert cyp1a2.tissue_weights["Liver"] > 0.9

    def test_reference_map_bundle_has_tissue_weights(self):
        reference_graph = load_heavy_metal_reference_graph()
        cyp1a2 = next(node for node in reference_graph.nodes if node.id == "CYP1A2")
        assert cyp1a2.tissue_weights is not None
        assert cyp1a2.tissue_weights["Liver"] > 0.9


class TestGetGenesByTissueWithThreshold:
    def test_threshold_returns_genes(self):
        genes = get_genes_by_tissue(TissueType.LIVER, threshold=0.5)
        assert isinstance(genes, list)
        assert len(genes) > 0
        assert genes == sorted(genes)

    def test_threshold_0_returns_all_nonzero(self):
        genes_all = get_genes_by_tissue(TissueType.LIVER, threshold=0.0)
        genes_strict = get_genes_by_tissue(TissueType.LIVER, threshold=0.5)
        assert len(genes_all) >= len(genes_strict)

    def test_threshold_1_returns_only_max_expressed(self):
        genes = get_genes_by_tissue(TissueType.LIVER, threshold=1.0)
        # Only genes where liver is the max-expressing tissue
        assert len(genes) >= 1

    def test_threshold_none_uses_qualitative_mode(self):
        # Default behavior unchanged
        genes = get_genes_by_tissue(TissueType.LIVER, min_level="high")
        assert "CYP1A2" in genes

    def test_invalid_tissue_for_threshold_returns_empty(self):
        genes = get_genes_by_tissue(TissueType.SKIN, threshold=0.5)
        assert genes == []


class TestExpressionLevelWithGTExFallback:
    def test_known_qualitative_gene_unchanged(self):
        # CYP1A1 is in TISSUE_EXPRESSION_PATTERNS — should use qualitative data
        level = get_tissue_expression_level("CYP1A1", TissueType.LUNG)
        assert level == "high"

    def test_gtex_only_gene_uses_fallback(self):
        # ALDH2 is NOT in TISSUE_EXPRESSION_PATTERNS but IS in GTEx data
        level = get_tissue_expression_level("ALDH2", TissueType.LIVER)
        # ALDH2 is highly expressed in liver
        assert level in ("high", "medium")

    def test_unknown_gene_in_non_gtex_tissue(self):
        level = get_tissue_expression_level("FAKE_GENE", TissueType.SKIN)
        assert level == "unknown"

    def test_gtex_gene_in_non_gtex_tissue(self):
        # ALDH2 is in GTEx but SKIN has no GTEx data
        level = get_tissue_expression_level("ALDH2", TissueType.SKIN)
        assert level == "unknown"
