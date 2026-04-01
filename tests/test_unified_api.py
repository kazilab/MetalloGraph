"""Tests for MetalloGraph.unified_api."""

from __future__ import annotations

import warnings

from MetalloGraph import build_full_legends_graph
from MetalloGraph.unified_api import (
    PatientProfileComparison,
    PatientRiskProfile,
    compare_patient_profiles,
    enrich_knowledge_graph,
    patient_risk_query,
    summarize_risk_profile,
)


def _high_risk_genotypes() -> dict[str, str]:
    return {
        "GSTM1": "null",
        "GSTT1": "present",
        "ALDH2": "*1/*2",
        "NAT2": "slow",
        "CYP1A1": "*2A/*2A",
        "CYP2E1": "UM_c1c1",
        "CYP1A2": "UM",
    }


def _baseline_genotypes() -> dict[str, str]:
    return {
        "GSTM1": "WT",
        "GSTT1": "WT",
        "ALDH2": "*1/*1",
        "NAT2": "rapid",
        "CYP1A1": "WT",
        "CYP2E1": "NM",
        "CYP1A2": "NM",
    }


class TestPatientRiskQuery:
    def test_high_risk_query_has_no_genotype_alias_warnings(self):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            profile = patient_risk_query(
                _high_risk_genotypes(),
                tissue="Lung",
                lifestyle={"smoking": True, "alcohol_heavy": True},
                exposure_scenario="smoker_heavy_drinker",
            )

        assert isinstance(profile, PatientRiskProfile)
        assert not any("Unrecognized diplotype" in str(w.message) for w in caught)

    def test_scenario_driven_query_returns_typed_profile(self):
        profile = patient_risk_query(
            _high_risk_genotypes(),
            tissue="Lung",
            lifestyle={
                "smoking": True,
                "alcohol_heavy": True,
                "alcohol_moderate": False,
                "occupational_exposure": True,
            },
            exposure_scenario="smoker_industrial_heavy_drinker",
        )

        assert isinstance(profile, PatientRiskProfile)
        assert profile.flux_profile is not None
        assert profile.exposure_profile is not None
        assert profile.interactions is not None
        assert profile.critical_warnings
        assert "Interaction factor" in profile.summary

    def test_questionnaire_driven_query_derives_lifestyle(self):
        profile = patient_risk_query(
            _high_risk_genotypes(),
            tissue="Liver",
            exposure_answers={
                "smoking_status": "current",
                "cigarettes_per_day": 25,
                "secondhand_smoke": True,
                "alcohol_status": "heavy",
                "drinks_per_week": 20,
                "grilled_meat_frequency": "daily",
                "processed_meat_frequency": "daily",
                "red_meat_servings": 7,
                "seafood_frequency": 1,
                "aflatoxin_exposure": True,
                "occupation_category": "manufacturing_industrial",
                "occupational_chemicals": ["benzene_petroleum", "chromium_vi", "TCE_solvents"],
                "urban_rural": "urban",
                "proximity_industrial": True,
                "water_source": "private_well",
                "arsenic_endemic_area": True,
                "sun_exposure": "moderate",
            },
        )

        assert isinstance(profile, PatientRiskProfile)
        assert profile.lifestyle["smoking"] is True
        assert profile.lifestyle["alcohol_heavy"] is True
        assert profile.lifestyle["occupational_exposure"] is True
        assert profile.exposure_scenario == "smoker_industrial_heavy_drinker"
        assert profile.exposure_profile is not None
        assert profile.exposure_profile.scenario_mapping["PAH"] != "general_population"
        assert profile.interactions is not None

    def test_can_disable_interaction_layer(self):
        profile = patient_risk_query(
            _baseline_genotypes(),
            tissue="Liver",
            lifestyle={"smoking": False},
            include_interactions=False,
        )

        assert isinstance(profile, PatientRiskProfile)
        assert profile.interactions is None
        assert "Interaction factor" not in profile.summary

    def test_partial_failures_return_usable_profile(self):
        profile = patient_risk_query(
            _baseline_genotypes(),
            tissue="NotATissue",
            lifestyle={"smoking": True},
        )

        assert isinstance(profile, PatientRiskProfile)
        assert "tissue" in profile.pipeline_errors
        assert profile.exposure_profile is not None
        assert "Pipeline errors:" in profile.summary


class TestSummaryAndComparison:
    def test_summarize_risk_profile_returns_text(self):
        profile = patient_risk_query(
            _high_risk_genotypes(),
            tissue="Lung",
            lifestyle={"smoking": True, "occupational_exposure": True},
        )

        summary = summarize_risk_profile(profile)
        assert isinstance(summary, str)
        assert "Patient risk assessment" in summary

    def test_compare_patient_profiles_identifies_more_concerning_profile(self):
        high_risk = patient_risk_query(
            _high_risk_genotypes(),
            tissue="Lung",
            lifestyle={
                "smoking": True,
                "alcohol_heavy": True,
                "occupational_exposure": True,
            },
        )
        baseline = patient_risk_query(
            _baseline_genotypes(),
            tissue="Lung",
            lifestyle={},
        )

        comparison = compare_patient_profiles(
            high_risk,
            baseline,
            left_label="High risk",
            right_label="Baseline",
        )

        assert isinstance(comparison, PatientProfileComparison)
        assert comparison.more_concerning_profile == "High risk"
        assert "High risk" in comparison.summary


class TestEnrichKnowledgeGraph:
    def test_returns_new_graph_without_mutating_input(self):
        graph = build_full_legends_graph()
        enriched = enrich_knowledge_graph(graph)

        original_cyp1a1 = next(node for node in graph.nodes if node.id == "CYP1A1")
        enriched_cyp1a1 = next(node for node in enriched.nodes if node.id == "CYP1A1")

        assert original_cyp1a1.tissue_weights is None
        assert enriched_cyp1a1.tissue_weights is not None
        assert enriched is not graph

    def test_tissue_weights_attached_to_enzyme_nodes(self):
        enriched = enrich_knowledge_graph(build_full_legends_graph(), attach_exposure_data=False, attach_kinetic_params=False)
        cyp1a1 = next(node for node in enriched.nodes if node.id == "CYP1A1")

        assert cyp1a1.tissue_weights is not None
        assert "Liver" in cyp1a1.tissue_weights
        assert "Lung" in cyp1a1.tissue_weights

    def test_exposure_data_attached_to_carcinogen_nodes(self):
        enriched = enrich_knowledge_graph(build_full_legends_graph(), attach_tissue_weights=False, attach_kinetic_params=False)
        bap = next(node for node in enriched.nodes if node.id == "BaP")
        nnk = next(node for node in enriched.nodes if node.id == "NNK")

        assert bap.exposure_scenarios is not None
        assert "smoker" in bap.exposure_scenarios
        assert nnk.exposure_scenarios is not None
        assert "smoker_one_pack" in nnk.exposure_scenarios

    def test_kinetic_params_attached_to_metabolic_edges(self):
        enriched = enrich_knowledge_graph(build_full_legends_graph(), attach_tissue_weights=False, attach_exposure_data=False)
        pah_edge = next(
            edge
            for edge in enriched.edges
            if edge.source == "CYP1A1" and edge.target == "BaP_epoxide"
        )

        assert pah_edge.kinetics is not None
        assert "PAH" in pah_edge.kinetics
        assert pah_edge.kinetics["PAH"]["pathway_type"] == "activation"

    def test_selective_enrichment_only_applies_requested_layers(self):
        enriched = enrich_knowledge_graph(
            build_full_legends_graph(),
            attach_tissue_weights=True,
            attach_kinetic_params=False,
            attach_exposure_data=False,
        )

        cyp1a1 = next(node for node in enriched.nodes if node.id == "CYP1A1")
        bap = next(node for node in enriched.nodes if node.id == "BaP")
        pah_edge = next(
            edge
            for edge in enriched.edges
            if edge.source == "CYP1A1" and edge.target == "BaP_epoxide"
        )

        assert cyp1a1.tissue_weights is not None
        assert bap.exposure_scenarios is None
        assert pah_edge.kinetics is None

    def test_empty_graph_no_error(self):
        from MetalloGraph.models import KnowledgeGraph

        enriched = enrich_knowledge_graph(KnowledgeGraph(nodes=[], edges=[]))
        assert enriched.nodes == []
        assert enriched.edges == []
