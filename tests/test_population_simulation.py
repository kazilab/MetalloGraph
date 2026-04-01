"""Tests for MetalloGraph.population_simulation."""

from __future__ import annotations

from MetalloGraph.population_simulation import (
    ALLELE_FREQUENCIES,
    ANCESTRY_DISTRIBUTION,
    CANCER_PHENOTYPES,
    GENOTYPE_CANCER_ORS,
    GxEAnalysisResult,
    ParticipantRiskSummary,
    PopulationSimulationResult,
    PopulationStats,
    SyntheticParticipant,
    ValidationResult,
    analyze_gxe_interactions,
    compute_population_stats,
    compute_roc_auc,
    generate_synthetic_cancer_labels,
    generate_synthetic_cohort,
    get_cancer_phenotype_definitions,
    run_participant_risk,
    run_population_simulation,
    validate_against_published_ors,
)


def _high_risk_participant(person_id: str = "TEST1") -> SyntheticParticipant:
    return SyntheticParticipant(
        person_id=person_id,
        genotypes={
            "GSTM1": "null",
            "GSTT1": "present",
            "ALDH2": "*1/*2",
            "NAT2": "slow",
            "CYP1A1": "*2A/*2A",
            "CYP2E1": "UM_c1c1",
        },
        ancestry="East Asian",
        ancestry_label="East Asian",
        lifestyle={
            "smoking": True,
            "alcohol_heavy": True,
            "alcohol_moderate": False,
            "occupational_exposure": True,
        },
        exposure_scenario="smoker_industrial_heavy_drinker",
    )


class TestSyntheticCohortGeneration:
    def test_generates_correct_count(self):
        cohort = generate_synthetic_cohort(25, seed=7)
        assert len(cohort) == 25
        assert all(isinstance(item, SyntheticParticipant) for item in cohort)

    def test_deterministic_with_seed(self):
        cohort_a = generate_synthetic_cohort(5, seed=17)
        cohort_b = generate_synthetic_cohort(5, seed=17)
        assert cohort_a == cohort_b

    def test_all_participants_have_expected_fields(self):
        participant = generate_synthetic_cohort(1, seed=11)[0]
        assert participant.person_id.startswith("SYN")
        assert participant.ancestry in ANCESTRY_DISTRIBUTION
        assert participant.genotypes
        assert participant.exposure_scenario
        assert set(participant.lifestyle) == {
            "smoking",
            "alcohol_heavy",
            "alcohol_moderate",
            "occupational_exposure",
        }


class TestAlleleFrequencies:
    def test_all_key_genes_present(self):
        for gene in ["CYP2D6", "CYP3A5", "CYP2C19", "CYP2C9", "CYP2B6", "GSTM1", "GSTT1", "ALDH2", "NAT2", "CYP1A1", "CYP2E1"]:
            assert gene in ALLELE_FREQUENCIES

    def test_frequencies_sum_to_one_per_ancestry(self):
        for ancestry_map in ALLELE_FREQUENCIES.values():
            for frequencies in ancestry_map.values():
                assert abs(sum(frequencies.values()) - 1.0) < 1e-9

    def test_gstm1_null_roughly_half_in_europeans(self):
        assert ALLELE_FREQUENCIES["GSTM1"]["European"]["null"] == 0.50

    def test_aldh2_star2_higher_in_east_asian(self):
        assert ALLELE_FREQUENCIES["ALDH2"]["East Asian"]["*1/*2"] > ALLELE_FREQUENCIES["ALDH2"]["European"]["*1/*2"]


class TestCancerPhenotypes:
    def test_11_cancer_types_defined_including_any_cancer(self):
        assert len(CANCER_PHENOTYPES) == 11
        assert "any_cancer" in CANCER_PHENOTYPES

    def test_lung_cancer_includes_pah(self):
        assert "PAH" in CANCER_PHENOTYPES["lung_cancer"]["carcinogen_classes"]
        assert "snomed_concept_ids" in CANCER_PHENOTYPES["lung_cancer"]

    def test_get_definitions_returns_copy(self):
        definitions = get_cancer_phenotype_definitions()
        definitions["lung_cancer"]["tissue"] = "Changed"
        assert CANCER_PHENOTYPES["lung_cancer"]["tissue"] == "Lung"


class TestSyntheticCancerLabels:
    def test_returns_dict_keyed_by_person_id(self):
        cohort = generate_synthetic_cohort(10, seed=3)
        labels = generate_synthetic_cancer_labels(cohort, seed=3)
        assert set(labels) == {participant.person_id for participant in cohort}

    def test_deterministic_with_seed(self):
        cohort = generate_synthetic_cohort(12, seed=4)
        labels_a = generate_synthetic_cancer_labels(cohort, seed=9)
        labels_b = generate_synthetic_cancer_labels(cohort, seed=9)
        assert labels_a == labels_b

    def test_genotype_effects_increase_high_risk_cases(self):
        cohort = [_high_risk_participant(f"HR{i}") for i in range(200)]
        with_effects = generate_synthetic_cancer_labels(cohort, seed=5, genotype_effects=True)
        without_effects = generate_synthetic_cancer_labels(cohort, seed=5, genotype_effects=False)
        n_cases_with = sum(1 for value in with_effects.values() if value["any_cancer"])
        n_cases_without = sum(1 for value in without_effects.values() if value["any_cancer"])
        assert n_cases_with > n_cases_without


class TestRunParticipantRisk:
    def test_returns_dataclass(self):
        summary = run_participant_risk(_high_risk_participant())
        assert isinstance(summary, ParticipantRiskSummary)
        assert summary.flux_classes
        assert summary.interaction_factor is not None
        assert summary.key_genotypes["GSTM1"] == "null"

    def test_baseline_participant(self):
        baseline = generate_synthetic_cohort(1, seed=101)[0]
        summary = run_participant_risk(baseline)
        assert isinstance(summary.critical_warnings, list)
        assert summary.error is None


class TestPopulationStatistics:
    def test_returns_dataclass(self):
        summaries = [run_participant_risk(participant) for participant in generate_synthetic_cohort(8, seed=13)]
        stats = compute_population_stats(summaries)
        assert isinstance(stats, PopulationStats)
        assert stats.n_total == 8
        assert sum(stats.ancestry_distribution.values()) == 8

    def test_high_risk_pathway_counts_populated(self):
        summaries = [run_participant_risk(_high_risk_participant(f"HR{i}")) for i in range(4)]
        stats = compute_population_stats(summaries)
        assert stats.high_risk_pathway_counts


class TestGxEAnalysis:
    def test_returns_list_of_dataclasses(self):
        cohort = generate_synthetic_cohort(20, seed=21)
        summaries = [run_participant_risk(participant) for participant in cohort]
        analyses = analyze_gxe_interactions(summaries)
        assert analyses
        assert all(isinstance(item, GxEAnalysisResult) for item in analyses)

    def test_published_or_matches_constant(self):
        cohort = generate_synthetic_cohort(20, seed=22)
        labels = generate_synthetic_cancer_labels(cohort, seed=22)
        summaries = [run_participant_risk(participant) for participant in cohort]
        analyses = validate_against_published_ors(summaries, labels)
        lookup = {item.interaction_name: item for item in analyses}
        assert lookup["GSTM1_null_smoking_lung"].published_or == GENOTYPE_CANCER_ORS["GSTM1_null_smoking_lung"]["published_OR"]


class TestROCAUC:
    def test_returns_dataclass(self):
        cohort = generate_synthetic_cohort(40, seed=31)
        labels = generate_synthetic_cancer_labels(cohort, seed=31)
        summaries = [run_participant_risk(participant) for participant in cohort]
        result = compute_roc_auc(summaries, labels)
        assert isinstance(result, ValidationResult)
        assert 0.0 <= result.roc_auc <= 1.0
        assert result.n_cases + result.n_controls <= len(summaries)


class TestRunPopulationSimulation:
    def test_returns_dataclass(self):
        result = run_population_simulation(n_synthetic=12, seed=41, validate=True)
        assert isinstance(result, PopulationSimulationResult)
        assert result.n_participants == 12
        assert result.population_stats.n_total == 12
        assert result.validation is not None
        assert "interaction_factor" in result.validation

    def test_custom_participants(self):
        participants = [_high_risk_participant("P1"), _high_risk_participant("P2")]
        result = run_population_simulation(participants=participants, validate=False)
        assert result.n_participants == 2
        assert result.validation is None
