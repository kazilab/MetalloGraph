"""Tests for MetalloGraph.interaction_engine."""

from __future__ import annotations

import pytest

from MetalloGraph.interaction_engine import (
    BASELINE_RISK_SCORES,
    CARCINOGEN_ENZYME_MAP,
    CompetitiveInhibitionResult,
    CriticalInteraction,
    EXPOSURE_PROFILES,
    EnzymeInductionProfile,
    GSHStatus,
    InteractionMatrixResult,
    SubstrateFluxChange,
    _compute_gsh_detox_penalty,
    _get_interaction_params,
    _load_interaction_params,
    cli_main,
    competitive_inhibition_flux,
    compute_interaction_matrix,
    enzyme_induction_modifier,
    get_interaction_profiles,
    gsh_depletion_model,
    identify_critical_interactions,
    run_interaction_validation_cases,
    run_validation_case_1,
    run_validation_case_2,
    run_validation_case_3,
    run_validation_case_4,
)


class TestInteractionDataLoading:
    def test_params_load(self):
        params = _load_interaction_params()
        assert isinstance(params, dict)
        assert "competitive_inhibition" in params
        assert "gsh_depletion" in params
        assert "enzyme_induction" in params
        assert "genotype_modifiers" in params
        assert "interaction_rules" in params

    def test_cache_reuse(self):
        assert _load_interaction_params() is _get_interaction_params()

    def test_competitive_inhibition_has_expected_enzymes(self):
        params = _get_interaction_params()
        enzymes = params["competitive_inhibition"]
        for enzyme in ["CYP2E1", "CYP1A2", "CYP1A1", "CYP3A4"]:
            assert enzyme in enzymes

    def test_exposure_profiles_catalog_is_available(self):
        profiles = get_interaction_profiles()
        assert "smoker" in profiles
        assert "JHBUI_10030" in profiles
        assert profiles == EXPOSURE_PROFILES
        assert profiles is not EXPOSURE_PROFILES


class TestEnzymeInductionModifier:
    def test_baseline_profile(self):
        result = enzyme_induction_modifier({})
        assert isinstance(result, EnzymeInductionProfile)
        assert result.active_inducers == []
        for enzyme, fold in result.enzyme_folds.items():
            assert fold == 1.0, enzyme

    def test_smoking_induces_ahR_pathway_enzymes(self):
        result = enzyme_induction_modifier({"smoking": True})
        assert result.enzyme_folds["CYP1A2"] == pytest.approx(1.55)
        assert result.enzyme_folds["CYP1A1"] == pytest.approx(3.0)
        assert result.enzyme_folds["CYP1B1"] == pytest.approx(2.0)
        assert "smoking" in result.active_inducers

    def test_heavy_alcohol_induces_cyp2e1(self):
        result = enzyme_induction_modifier({"alcohol_heavy": True})
        assert result.enzyme_folds["CYP2E1"] == pytest.approx(5.0)
        assert result.enzyme_folds["CYP3A4"] == pytest.approx(0.8)
        assert "chronic_alcohol" in result.active_inducers

    def test_combined_profile_keeps_highest_fold(self):
        result = enzyme_induction_modifier(
            {"heavy_smoking": True, "alcohol_heavy": True, "chronic_alcohol": True}
        )
        assert result.enzyme_folds["CYP1A2"] == pytest.approx(2.0)
        assert result.enzyme_folds["CYP2E1"] == pytest.approx(5.0)
        assert "heavy_smoking_chronic_alcohol_combined" in result.active_inducers


class TestCompetitiveInhibitionFlux:
    def test_single_substrate_has_no_competition(self):
        result = competitive_inhibition_flux("CYP2E1", {"benzene": 10.0})
        assert isinstance(result, CompetitiveInhibitionResult)
        benzene = result.substrates["benzene"]
        assert isinstance(benzene, SubstrateFluxChange)
        assert benzene.single_flux == pytest.approx(benzene.competitive_flux)
        assert benzene.flux_change_fraction == pytest.approx(0.0)

    def test_ethanol_competition_reduces_benzene_flux(self):
        baseline = competitive_inhibition_flux("CYP2E1", {"benzene": 10.0})
        competitive = competitive_inhibition_flux("CYP2E1", {"benzene": 10.0, "ethanol": 2000.0})
        assert competitive.substrates["benzene"].competitive_flux < baseline.substrates["benzene"].competitive_flux
        assert competitive.substrates["benzene"].flux_change_fraction < 0

    def test_hill_kinetics_for_afb1(self):
        result = competitive_inhibition_flux("CYP3A4", {"AFB1": 49.6})
        afb1 = result.substrates["AFB1"]
        assert afb1.single_flux == pytest.approx(0.5, abs=1e-3)
        assert afb1.product == "AFB1_8_9_epoxide"
        assert afb1.product_carcinogenic is True

    def test_genotype_modifier_scales_flux(self):
        baseline = competitive_inhibition_flux("CYP2E1", {"benzene": 10.0})
        reduced = competitive_inhibition_flux(
            "CYP2E1",
            {"benzene": 10.0},
            genotype_modifiers={"CYP2E1": 0.5},
        )
        assert reduced.substrates["benzene"].single_flux == pytest.approx(
            baseline.substrates["benzene"].single_flux * 0.5,
            rel=1e-4,
        )

    def test_unknown_enzyme_raises(self):
        with pytest.raises(ValueError, match="Unknown enzyme"):
            competitive_inhibition_flux("CYP9Z9", {"x": 1.0})


class TestGSHDepletionModel:
    def test_no_exposure_baseline(self):
        result = gsh_depletion_model({})
        assert isinstance(result, GSHStatus)
        assert result.fraction_normal == pytest.approx(1.0)
        assert result.tipping_point_reached is False
        assert result.time_to_depletion_h is None

    def test_single_pah_exposure_consumes_gsh(self):
        result = gsh_depletion_model({"PAH": 1.0})
        assert result.consumption_rate_umol_h_g > 0
        assert result.fraction_normal < 1.0
        assert result.tipping_point_reached is False

    def test_high_chromium_reaches_tipping_point(self):
        result = gsh_depletion_model({"chromium_VI": 50.0})
        assert result.consumption_exceeds_synthesis is True
        assert result.tipping_point_reached is True
        assert result.time_to_depletion_h is not None
        assert "Chromium(VI) reduction" in result.impaired_pathways

    def test_direct_rate_keys_are_supported(self):
        result = gsh_depletion_model({"chromium_VI_umol_h_g": 5.0, "arsenic_umol_h_g": 2.0})
        assert "chromium_VI" in result.individual_contributions
        assert "arsenic_methylation" in result.individual_contributions


class TestGSHPenalty:
    def test_normal_gsh_has_no_penalty(self):
        assert _compute_gsh_detox_penalty("PAH", 1.0, {}) == pytest.approx(1.0)

    def test_low_gsh_and_gstm1_null_increase_penalty(self):
        penalty = _compute_gsh_detox_penalty("PAH", 0.1, {"GSTM1": "null"})
        assert penalty > 2.5


class TestComputeInteractionMatrix:
    def test_returns_dataclass(self):
        result = compute_interaction_matrix({"PAH": 1.0, "benzene": 1.0})
        assert isinstance(result, InteractionMatrixResult)
        assert result.total_independent_risk > 0
        assert result.total_interaction_risk > 0

    def test_smoker_and_drinker_profile_is_more_synergistic(self):
        smoker = compute_interaction_matrix(
            {"PAH": 3.0, "NNK": 4.0, "HCA": 1.5, "benzene": 6.0, "acrolein": 5.0},
            lifestyle={"smoking": True},
        )
        smoker_drinker = compute_interaction_matrix(
            {
                "PAH": 3.0,
                "NNK": 4.0,
                "HCA": 2.0,
                "benzene": 6.0,
                "NDMA": 2.0,
                "acrolein": 6.0,
                "acetaldehyde": 3.0,
                "ethanol": 8.0,
            },
            lifestyle={"smoking": True, "alcohol_heavy": True, "chronic_alcohol": True},
        )
        assert smoker_drinker.total_interaction_risk > smoker.total_interaction_risk
        assert smoker_drinker.interaction_factor >= smoker.interaction_factor

    def test_industrial_profile_depletes_gsh(self):
        result = compute_interaction_matrix(
            {"chromium_VI": 40.0, "benzene": 10.0, "PAH": 2.0, "cadmium": 3.0},
            genotypes={"GSTM1": "null"},
            lifestyle={"smoking": False},
        )
        assert result.gsh_status.fraction_normal < 0.5
        assert result.gsh_status.consumption_rate_umol_h_g > 0
        assert result.synergy_matrix
        assert result.summary

    def test_source_case_1_matches_reference_values(self):
        result = compute_interaction_matrix(
            EXPOSURE_PROFILES["smoker_heavy_drinker"]["exposure"],
            genotypes={"GSTM1": "active", "CYP2E1": "NM", "CYP1A2": "NM"},
            tissue="Liver",
            lifestyle=EXPOSURE_PROFILES["smoker_heavy_drinker"]["lifestyle"],
        )
        assert result.total_interaction_risk == pytest.approx(1589.794)
        assert result.interaction_factor == pytest.approx(2.9224)

    def test_source_case_2_gsh_profile_matches_reference_values(self):
        result = compute_interaction_matrix(
            EXPOSURE_PROFILES["smoker_industrial_worker"]["exposure"],
            genotypes={"GSTM1": "null", "CYP2E1": "NM"},
            tissue="Liver",
            lifestyle=EXPOSURE_PROFILES["smoker_industrial_worker"]["lifestyle"],
        )
        assert result.gsh_status.consumption_rate_umol_h_g == pytest.approx(12.25)
        assert result.gsh_status.fraction_normal == pytest.approx(0.705)
        assert result.interaction_factor == pytest.approx(1.8347)

    def test_source_case_4_matches_reference_values(self):
        result = compute_interaction_matrix(
            EXPOSURE_PROFILES["JHBUI_10030"]["exposure"],
            genotypes=EXPOSURE_PROFILES["JHBUI_10030"]["genotypes"],
            tissue="Liver",
            lifestyle=EXPOSURE_PROFILES["JHBUI_10030"]["lifestyle"],
        )
        assert result.total_independent_risk == pytest.approx(498.9)
        assert result.total_interaction_risk == pytest.approx(1185.906)
        assert result.interaction_factor == pytest.approx(2.377)


class TestIdentifyCriticalInteractions:
    def test_gstm1_null_returns_warning(self):
        result = identify_critical_interactions({"GSTM1": "null"})
        assert result
        assert isinstance(result[0], CriticalInteraction)
        assert any("GSTM1-null" in item.interaction for item in result)

    def test_aldh2_heterozygote_returns_warning(self):
        result = identify_critical_interactions({"ALDH2": "*1/*2"})
        assert any("ALDH2" in item.interaction for item in result)

    def test_wildtype_has_fewer_warnings_than_high_risk_profile(self):
        wildtype = identify_critical_interactions({})
        high_risk = identify_critical_interactions({"GSTM1": "null", "ALDH2": "*1/*2", "NQO1": "homozygous_609TT"})
        assert len(high_risk) > len(wildtype)

    def test_sorted_by_severity(self):
        result = identify_critical_interactions({"GSTM1": "null", "ALDH2": "*1/*2"})
        severities = [item.severity for item in result]
        ranks = [{"CRITICAL": 3, "HIGH": 2, "MODERATE": 1}[severity] for severity in severities]
        assert ranks == sorted(ranks, reverse=True)


class TestValidationAndCli:
    def test_run_validation_case_1_returns_results(self):
        smoking, smoking_drinking = run_validation_case_1()
        assert isinstance(smoking, InteractionMatrixResult)
        assert isinstance(smoking_drinking, InteractionMatrixResult)

    def test_run_validation_case_2_returns_result(self):
        result = run_validation_case_2()
        assert isinstance(result, InteractionMatrixResult)

    def test_run_validation_case_3_returns_flux_results(self):
        baseline, dbtex = run_validation_case_3()
        assert isinstance(baseline, CompetitiveInhibitionResult)
        assert isinstance(dbtex, CompetitiveInhibitionResult)

    def test_run_validation_case_4_returns_result(self):
        result = run_validation_case_4()
        assert isinstance(result, InteractionMatrixResult)

    def test_run_interaction_validation_cases_prints_completion(self, capsys):
        run_interaction_validation_cases()
        captured = capsys.readouterr()
        assert "All validation cases complete." in captured.out

    def test_cli_list_profiles_returns_zero(self, capsys):
        rc = cli_main(["--list-profiles"])
        captured = capsys.readouterr()
        assert rc == 0
        assert "JHBUI_10030" in captured.out

    def test_cli_validate_returns_zero(self, capsys):
        rc = cli_main(["--validate"])
        captured = capsys.readouterr()
        assert rc == 0
        assert "All validation cases complete." in captured.out


class TestConstants:
    def test_afb1_has_highest_baseline_risk(self):
        assert BASELINE_RISK_SCORES["AFB1"] == max(BASELINE_RISK_SCORES.values())

    def test_pah_uses_cyp1a1_and_cyp1b1(self):
        assert CARCINOGEN_ENZYME_MAP["PAH"] == ["CYP1A1", "CYP1B1"]
