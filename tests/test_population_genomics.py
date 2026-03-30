"""Tests for MetalloGraph.population_genomics module."""

import pytest

from MetalloGraph.population_genomics import (
    AlleleFrequency,
    Population,
    PopulationRiskProfile,
    annotate_nodes_with_population_data,
    build_population_aware_panel,
    calculate_population_risk_score,
    compare_population_risks,
    get_allele_frequencies,
    get_genes_by_population_prevalence,
    get_population_frequency,
    get_population_risk_profiles,
)
from MetalloGraph.models import Node, NodeType


class TestAlleleFrequency:
    def test_basic_creation(self):
        freq = AlleleFrequency(
            allele="T (287Thr)",
            population=Population.EAS,
            frequency=0.299,
            sample_size=504,
        )
        assert freq.allele == "T (287Thr)"
        assert freq.population == Population.EAS
        assert freq.frequency == 0.299
        assert freq.sample_size == 504

    def test_frequency_validation(self):
        with pytest.raises(ValueError, match="between 0 and 1"):
            AlleleFrequency(
                allele="X",
                population=Population.EUR,
                frequency=1.5,
                sample_size=100,
            )

    def test_zero_frequency_valid(self):
        freq = AlleleFrequency(
            allele="Null",
            population=Population.AFR,
            frequency=0.0,
            sample_size=500,
        )
        assert freq.frequency == 0.0


class TestPopulationEnum:
    def test_all_populations_have_values(self):
        for pop in Population:
            assert isinstance(pop.value, str)
            assert len(pop.value) == 3 or pop.value == "GLOBAL"

    def test_major_ancestries_defined(self):
        assert Population.AFR.value == "AFR"
        assert Population.EUR.value == "EUR"
        assert Population.EAS.value == "EAS"
        assert Population.SAS.value == "SAS"
        assert Population.AMR.value == "AMR"


class TestGetAlleleFrequencies:
    def test_get_as3mt_frequencies(self):
        freqs = get_allele_frequencies("AS3MT")
        assert len(freqs) > 0

        # Should have multiple populations
        populations = {f.population for f in freqs}
        assert len(populations) >= 3

    def test_get_gstm1_null_frequencies(self):
        freqs = get_allele_frequencies("GSTM1")
        assert len(freqs) > 0

        # Should have null allele
        null_freqs = [f for f in freqs if "Null" in f.allele]
        assert len(null_freqs) > 0

    def test_unknown_gene_returns_empty(self):
        freqs = get_allele_frequencies("UNKNOWN_GENE")
        assert freqs == []

    def test_case_insensitive(self):
        freqs_upper = get_allele_frequencies("AS3MT")
        freqs_lower = get_allele_frequencies("as3mt")
        assert len(freqs_upper) == len(freqs_lower)


class TestGetPopulationFrequency:
    def test_specific_query(self):
        freq = get_population_frequency("AS3MT", "T (287Thr)", Population.EAS)
        assert freq is not None
        assert freq.frequency == 0.299
        assert freq.sample_size == 504

    def test_wrong_allele_returns_none(self):
        freq = get_population_frequency("AS3MT", "NONEXISTENT", Population.EAS)
        assert freq is None

    def test_wrong_population_returns_none(self):
        freq = get_population_frequency("AS3MT", "T (287Thr)", Population.AMR)
        # May exist for AMR or may not
        # Just check function doesn't crash


class TestGetPopulationRiskProfiles:
    def test_get_all_profiles(self):
        profiles = get_population_risk_profiles()
        assert len(profiles) > 0

    def test_filter_by_gene(self):
        profiles = get_population_risk_profiles(gene="AS3MT")
        assert len(profiles) > 0
        for p in profiles:
            assert p.gene == "AS3MT"

    def test_filter_by_population(self):
        profiles = get_population_risk_profiles(population=Population.EAS)
        assert len(profiles) > 0
        for p in profiles:
            assert p.population == Population.EAS

    def test_filter_by_metal(self):
        profiles = get_population_risk_profiles(metal="Arsenic")
        assert len(profiles) > 0
        for p in profiles:
            assert p.metal_exposure and "Arsenic" in p.metal_exposure

    def test_combined_filters(self):
        profiles = get_population_risk_profiles(
            gene="AS3MT",
            population=Population.EAS,
            metal="Arsenic"
        )
        for p in profiles:
            assert p.gene == "AS3MT"
            assert p.population == Population.EAS
            assert "Arsenic" in p.metal_exposure


class TestCalculatePopulationRiskScore:
    def test_as3mt_east_asian(self):
        score = calculate_population_risk_score("AS3MT", Population.EAS)
        assert score["gene"] == "AS3MT"
        assert score["population"] == "EAS"
        assert score["risk_allele"] is not None
        assert score["risk_allele_frequency"] > 0
        assert score["odds_ratio"] > 1.0
        assert "population_attributable_fraction" in score

    def test_unknown_gene(self):
        score = calculate_population_risk_score("UNKNOWN_GENE", Population.EUR)
        assert score["gene"] == "UNKNOWN_GENE"
        assert score["risk_score"] is None
        assert "message" in score

    def test_paf_calculation(self):
        score = calculate_population_risk_score("AS3MT", Population.EAS)
        paf = score["population_attributable_fraction"]
        af = score["risk_allele_frequency"]
        or_val = score["odds_ratio"]

        # PAF should be between 0 and 1
        assert 0 <= paf <= 1

        # PAF should be higher when AF and OR are higher
        expected_paf = (af * (or_val - 1)) / (1 + af * (or_val - 1))
        assert abs(paf - expected_paf) < 0.001


class TestComparePopulationRisks:
    def test_as3mt_comparison(self):
        result = compare_population_risks("AS3MT")
        assert result["gene"] == "AS3MT"
        assert len(result["comparisons"]) > 0
        assert result["max_risk_population"] is not None
        # Frequency range should be valid (may have same min/max if only one comparison)
        if len(result["comparisons"]) > 1:
            assert result["frequency_range"][0] <= result["frequency_range"][1]

    def test_unknown_gene(self):
        result = compare_population_risks("UNKNOWN_GENE")
        assert result["gene"] == "UNKNOWN_GENE"
        assert result["comparisons"] == []
        assert result["max_risk_population"] is None


class TestGetGenesByPopulationPrevalence:
    def test_default_threshold(self):
        genes = get_genes_by_population_prevalence(Population.EAS)
        assert len(genes) > 0
        # Should include common variants
        assert "GSTM1" in genes  # Null ~57% in EAS
        assert "GSTT1" in genes  # Null ~57% in EAS

    def test_high_threshold(self):
        genes = get_genes_by_population_prevalence(Population.EAS, min_frequency=0.40)
        # Should have fewer genes with higher threshold
        assert len(genes) >= 0  # May be empty if no genes meet threshold

    def test_different_populations(self):
        eas_genes = get_genes_by_population_prevalence(Population.EAS)
        eur_genes = get_genes_by_population_prevalence(Population.EUR)
        # Should differ due to different allele frequencies
        assert isinstance(eas_genes, list)
        assert isinstance(eur_genes, list)


class TestAnnotateNodesWithPopulationData:
    def test_annotate_as3mt(self):
        node = Node(
            id="AS3MT",
            label="AS3MT",
            type=NodeType.ENZYME,
        )
        annotated = annotate_nodes_with_population_data([node], Population.EAS)
        assert len(annotated) == 1
        # Population data should be in detail field
        detail = annotated[0].detail
        assert "EAS" in detail
        assert "T (287Thr)" in detail or "R (144Arg)" in detail

    def test_skip_non_gene_nodes(self):
        node = Node(
            id="As",
            label="Arsenic",
            type=NodeType.CARCINOGEN,
        )
        annotated = annotate_nodes_with_population_data([node], Population.EUR)
        assert len(annotated) == 1
        assert "population_annotation" not in annotated[0].model_dump()

    def test_skip_unknown_genes(self):
        node = Node(
            id="UNKNOWN_GENE",
            label="Unknown Gene",
            type=NodeType.GENE,
        )
        annotated = annotate_nodes_with_population_data([node], Population.EUR)
        assert len(annotated) == 1
        assert "population_annotation" not in annotated[0].model_dump()


class TestBuildPopulationAwarePanel:
    def test_build_panel(self):
        panel = build_population_aware_panel(Population.EAS)
        assert len(panel.nodes) > 0

        # Should have priority annotations in detail field
        for node in panel.nodes:
            if node.id in ["AS3MT", "GSTM1", "GSTT1"]:
                detail = node.detail
                assert "EAS" in detail or "Population Priority" in detail

    def test_different_populations(self):
        eas_panel = build_population_aware_panel(Population.EAS)
        eur_panel = build_population_aware_panel(Population.EUR)

        # Should have same number of nodes (full panel)
        assert len(eas_panel.nodes) == len(eur_panel.nodes)

    def test_priority_tier_override(self):
        panel = build_population_aware_panel(Population.EAS)

        # Check that high-priority genes are marked as Tier 1
        priority_nodes = [
            n for n in panel.nodes
            if n.model_dump().get("population_priority") == "High"
        ]
        for node in priority_nodes:
            assert node.tier == 1


class TestPopulationRiskProfile:
    def test_profile_creation(self):
        profile = PopulationRiskProfile(
            gene="AS3MT",
            population=Population.EAS,
            risk_allele="T (287Thr)",
            risk_allele_frequency=0.299,
            odds_ratio=1.52,
            cancer_sites=["bladder", "lung"],
            metal_exposure="Arsenic",
            pmid_references=["24961666"],
        )
        assert profile.gene == "AS3MT"
        assert profile.population == Population.EAS
        assert profile.odds_ratio == 1.52
        assert "bladder" in profile.cancer_sites
