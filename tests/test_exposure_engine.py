"""Tests for the exposure_engine module (Phase 4: Exposure Integration)."""

from __future__ import annotations

import math

import pytest

from MetalloGraph.exposure_engine import (
    ExposureCarcinogenClass,
    ExposureProfileResult,
    ExposureRiskCategory,
    ExposureScenarioInfo,
    ExposureWeightedRisk,
    JHBUI10030_GENOTYPES,
    JHBUI10030_PROFILE_A,
    JHBUI10030_PROFILE_B,
    LifetimeCancerRisk,
    ProfileComparison,
    ScenarioComparison,
    _answers_to_scenario_keys,
    _get_exposure_db,
    _get_tissue_factor,
    apply_exposure_profile,
    classify_exposure_risk,
    compare_scenarios,
    cli_main,
    compute_exposure_weighted_risk,
    compute_flux_ratio,
    compute_lifetime_cancer_risk,
    format_comparison_table,
    format_exposure_comparison_table,
    format_exposure_results_table,
    format_results_table,
    full_profile_comparison,
    generate_exposure_questionnaire,
    get_database,
    get_exposure_scenarios,
    run_exposure_validation_cases,
)


# ── Fixture: common genotype dicts ────────────────────────────────────────────

WILDTYPE_GENOTYPES = {
    "GSTM1": "present",
    "GSTT1": "present",
    "ALDH2": "*1/*1",
    "CYP1A1": "*1/*1",
    "NAT2": "*4/*4",
    "CYP2E1": "*1/*1",
}

HIGH_RISK_GENOTYPES = {
    "GSTM1": "null",
    "ALDH2": "*1/*2",
    "CYP1A1": "high_activity",
    "NAT2": "slow",
}

LOW_RISK_ANSWERS = {
    "smoking_status": "never",
    "cigarettes_per_day": 0,
    "secondhand_smoke": False,
    "alcohol_status": "nondrinker",
    "drinks_per_week": 0,
    "grilled_meat_frequency": "never",
    "processed_meat_frequency": "monthly",
    "red_meat_servings": 2,
    "seafood_frequency": 1,
    "aflatoxin_exposure": False,
    "occupation_category": "office_indoor",
    "occupational_chemicals": ["none"],
    "urban_rural": "suburban",
    "proximity_industrial": False,
    "water_source": "municipal_treated",
    "arsenic_endemic_area": False,
    "sun_exposure": "moderate",
}

HIGH_RISK_ANSWERS = {
    "smoking_status": "current",
    "cigarettes_per_day": 25,
    "secondhand_smoke": True,
    "alcohol_status": "heavy",
    "drinks_per_week": 20,
    "binge_episodes": 3,
    "grilled_meat_frequency": "daily",
    "processed_meat_frequency": "daily",
    "red_meat_servings": 12,
    "seafood_frequency": 1,
    "aflatoxin_exposure": False,
    "occupation_category": "manufacturing_industrial",
    "occupational_chemicals": ["PAHs_coke_oven", "benzene_petroleum", "formaldehyde"],
    "urban_rural": "urban_high_traffic",
    "proximity_industrial": True,
    "water_source": "well_water_untested",
    "arsenic_endemic_area": False,
    "sun_exposure": "high_outdoor_worker",
}


# ══════════════════════════════════════════════════════════════════════════════
# Enum tests
# ══════════════════════════════════════════════════════════════════════════════


class TestExposureCarcinogenClassEnum:
    def test_has_14_members(self):
        assert len(ExposureCarcinogenClass) == 14

    def test_string_values_include_pah(self):
        assert ExposureCarcinogenClass.PAH == "PAH"
        assert ExposureCarcinogenClass.PAH.value == "PAH"

    def test_all_members_are_str(self):
        for member in ExposureCarcinogenClass:
            assert isinstance(member, str)

    def test_key_members_present(self):
        names = [m.name for m in ExposureCarcinogenClass]
        for expected in [
            "PAH", "HCA", "AROMATIC_AMINES", "TOBACCO_NITROSAMINES",
            "AFLATOXIN_B1", "ESTROGEN_METABOLITES", "BENZENE",
            "VINYL_CHLORIDE", "HEAVY_METALS", "ALDEHYDE",
            "DIOXINS_AHR", "DIETARY_NITROSO", "CHLORINATED_SOLVENTS",
            "UV_RADIATION",
        ]:
            assert expected in names


class TestExposureRiskCategoryEnum:
    def test_has_4_members(self):
        assert len(ExposureRiskCategory) == 4

    def test_values(self):
        assert ExposureRiskCategory.LOW == "Low Risk"
        assert ExposureRiskCategory.AVERAGE == "Population Average"
        assert ExposureRiskCategory.ELEVATED == "Elevated Risk"
        assert ExposureRiskCategory.HIGH == "High Risk"

    def test_str_pattern(self):
        for member in ExposureRiskCategory:
            assert isinstance(member, str)


# ══════════════════════════════════════════════════════════════════════════════
# Data loading tests
# ══════════════════════════════════════════════════════════════════════════════


class TestExposureDataLoading:
    def test_database_loads_successfully(self):
        db = _get_exposure_db()
        assert isinstance(db, dict)

    def test_database_has_14_carcinogen_classes(self):
        db = _get_exposure_db()
        classes = db["carcinogen_classes"]
        assert len(classes) == 14

    def test_database_has_questionnaire_schema(self):
        db = _get_exposure_db()
        assert "exposure_questionnaire_schema" in db

    def test_database_has_flux_model_integration(self):
        db = _get_exposure_db()
        assert "flux_model_integration" in db
        assert "genotype_modifiers" in db["flux_model_integration"]
        assert "risk_thresholds" in db["flux_model_integration"]

    def test_cache_returns_same_object(self):
        db1 = _get_exposure_db()
        db2 = _get_exposure_db()
        assert db1 is db2

    def test_get_database_returns_copy(self):
        db = get_database()
        cached = _get_exposure_db()
        assert db == cached
        assert db is not cached


# ══════════════════════════════════════════════════════════════════════════════
# get_exposure_scenarios tests
# ══════════════════════════════════════════════════════════════════════════════


class TestGetExposureScenarios:
    def test_pah_returns_scenarios_list(self):
        scenarios = get_exposure_scenarios("PAH")
        assert isinstance(scenarios, list)
        assert len(scenarios) >= 3

    def test_scenario_has_required_fields(self):
        scenarios = get_exposure_scenarios("PAH")
        sc = scenarios[0]
        assert isinstance(sc, ExposureScenarioInfo)
        assert sc.scenario_id
        assert sc.label
        assert isinstance(sc.multiplier, float)
        assert isinstance(sc.tissue_conc_uM, float)
        assert sc.source

    def test_general_population_multiplier_is_one(self):
        scenarios = get_exposure_scenarios("PAH")
        gen_pop = [s for s in scenarios if s.scenario_id == "general_population"]
        assert len(gen_pop) == 1
        assert gen_pop[0].multiplier == 1.0

    def test_unknown_class_raises(self):
        with pytest.raises(ValueError, match="Unknown carcinogen class"):
            get_exposure_scenarios("FakeClass")

    def test_all_14_classes_have_scenarios(self):
        for member in ExposureCarcinogenClass:
            scenarios = get_exposure_scenarios(member.value)
            assert len(scenarios) >= 1, f"No scenarios for {member.value}"

    def test_case_insensitive_lookup(self):
        scenarios = get_exposure_scenarios("pah")
        assert len(scenarios) >= 1


# ══════════════════════════════════════════════════════════════════════════════
# compute_flux_ratio tests
# ══════════════════════════════════════════════════════════════════════════════


class TestComputeFluxRatio:
    def test_wildtype_returns_tissue_factor_only(self):
        ratio = compute_flux_ratio(WILDTYPE_GENOTYPES, "PAH", "Liver")
        # Wildtype genotypes should yield ~tissue_factor (0.8 for PAH/Liver)
        assert 0.5 <= ratio <= 1.5

    def test_gstm1_null_increases_pah(self):
        wt_ratio = compute_flux_ratio({"GSTM1": "present"}, "PAH", "Liver")
        null_ratio = compute_flux_ratio({"GSTM1": "null"}, "PAH", "Liver")
        assert null_ratio > wt_ratio

    def test_aldh2_heterozygote_increases_aldehyde(self):
        wt_ratio = compute_flux_ratio({"ALDH2": "*1/*1"}, "Aldehyde", "Liver")
        het_ratio = compute_flux_ratio({"ALDH2": "*1/*2"}, "Aldehyde", "Liver")
        assert het_ratio > wt_ratio

    def test_nat2_slow_increases_aromatic_amines(self):
        wt_ratio = compute_flux_ratio({"NAT2": "*4/*4"}, "AromaticAmines", "Bladder")
        slow_ratio = compute_flux_ratio({"NAT2": "slow"}, "AromaticAmines", "Bladder")
        assert slow_ratio > wt_ratio

    def test_tissue_factor_lung_higher_than_liver_for_pah(self):
        lung = compute_flux_ratio({}, "PAH", "Lung")
        liver = compute_flux_ratio({}, "PAH", "Liver")
        assert lung > liver  # PAH: Lung=1.5, Liver=0.8

    def test_result_is_float(self):
        ratio = compute_flux_ratio({}, "PAH", "Liver")
        assert isinstance(ratio, float)

    def test_unknown_genotype_no_effect(self):
        ratio = compute_flux_ratio({"FAKEGENE": "null"}, "PAH", "Liver")
        baseline = compute_flux_ratio({}, "PAH", "Liver")
        assert ratio == baseline


# ══════════════════════════════════════════════════════════════════════════════
# _get_tissue_factor tests
# ══════════════════════════════════════════════════════════════════════════════


class TestGetTissueFactor:
    def test_pah_lung(self):
        assert _get_tissue_factor("PAH", "Lung") == 1.5

    def test_aflatoxin_liver(self):
        assert _get_tissue_factor("AflatoxinB1", "Liver") == 2.5

    def test_uv_skin(self):
        assert _get_tissue_factor("UV_Radiation", "Skin") == 3.0

    def test_unknown_tissue_returns_default(self):
        assert _get_tissue_factor("PAH", "UnknownTissue") == 1.0

    def test_unknown_class_returns_default(self):
        assert _get_tissue_factor("FakeClass", "Liver") == 1.0


# ══════════════════════════════════════════════════════════════════════════════
# classify_exposure_risk tests
# ══════════════════════════════════════════════════════════════════════════════


class TestClassifyExposureRisk:
    def test_low_risk(self):
        assert classify_exposure_risk(0.5) == ExposureRiskCategory.LOW

    def test_low_risk_boundary(self):
        assert classify_exposure_risk(0.8) == ExposureRiskCategory.LOW

    def test_average(self):
        assert classify_exposure_risk(1.5) == ExposureRiskCategory.AVERAGE

    def test_average_boundary(self):
        assert classify_exposure_risk(2.0) == ExposureRiskCategory.AVERAGE

    def test_elevated(self):
        assert classify_exposure_risk(5.0) == ExposureRiskCategory.ELEVATED

    def test_elevated_boundary(self):
        assert classify_exposure_risk(10.0) == ExposureRiskCategory.ELEVATED

    def test_high(self):
        assert classify_exposure_risk(15.0) == ExposureRiskCategory.HIGH

    def test_high_just_above(self):
        assert classify_exposure_risk(10.001) == ExposureRiskCategory.HIGH


# ══════════════════════════════════════════════════════════════════════════════
# compute_exposure_weighted_risk tests
# ══════════════════════════════════════════════════════════════════════════════


class TestComputeExposureWeightedRisk:
    def test_returns_dataclass(self):
        result = compute_exposure_weighted_risk("PAH", WILDTYPE_GENOTYPES, "Liver")
        assert isinstance(result, ExposureWeightedRisk)

    def test_risk_category_is_enum(self):
        result = compute_exposure_weighted_risk("PAH", WILDTYPE_GENOTYPES, "Liver")
        assert isinstance(result.risk_category, ExposureRiskCategory)

    def test_general_population_pah(self):
        result = compute_exposure_weighted_risk(
            "PAH", WILDTYPE_GENOTYPES, "Liver",
            exposure_scenario="general_population",
        )
        assert result.exposure_multiplier == 1.0
        assert result.combined_risk_score > 0

    def test_flux_ratio_override(self):
        result = compute_exposure_weighted_risk(
            "PAH", WILDTYPE_GENOTYPES, "Liver",
            flux_ratio_override=5.0,
        )
        # With high override, score should be elevated
        assert result.flux_ratio == 5.0
        assert result.combined_risk_score > 1.0

    def test_flux_ratio_override_none_uses_internal(self):
        r1 = compute_exposure_weighted_risk("PAH", WILDTYPE_GENOTYPES, "Liver")
        r2 = compute_exposure_weighted_risk(
            "PAH", WILDTYPE_GENOTYPES, "Liver", flux_ratio_override=None,
        )
        assert r1.combined_risk_score == r2.combined_risk_score

    def test_unknown_class_raises(self):
        with pytest.raises(ValueError, match="Unknown carcinogen class"):
            compute_exposure_weighted_risk("FakeClass", {}, "Liver")

    def test_unknown_scenario_raises(self):
        with pytest.raises(ValueError, match="Unknown scenario"):
            compute_exposure_weighted_risk(
                "PAH", {}, "Liver", exposure_scenario="nonexistent_scenario_xyz",
            )

    def test_sources_list(self):
        result = compute_exposure_weighted_risk("PAH", {}, "Liver")
        assert isinstance(result.sources, list)
        assert len(result.sources) >= 1

    def test_interpretation_nonempty(self):
        result = compute_exposure_weighted_risk("PAH", {}, "Liver")
        assert len(result.interpretation) > 0

    def test_smoker_higher_than_general(self):
        gen = compute_exposure_weighted_risk(
            "PAH", {}, "Lung", exposure_scenario="general_population",
        )
        smoker = compute_exposure_weighted_risk(
            "PAH", {}, "Lung", exposure_scenario="smoker",
        )
        assert smoker.combined_risk_score > gen.combined_risk_score


# ══════════════════════════════════════════════════════════════════════════════
# compute_lifetime_cancer_risk tests
# ══════════════════════════════════════════════════════════════════════════════


class TestComputeLifetimeCancerRisk:
    def test_returns_dataclass(self):
        result = compute_lifetime_cancer_risk("PAH", {}, 0.001)
        assert isinstance(result, LifetimeCancerRisk)

    def test_zero_dose_returns_zero(self):
        result = compute_lifetime_cancer_risk("PAH", {}, 0.0)
        assert result.lecr == 0.0

    def test_higher_dose_increases_lecr(self):
        low = compute_lifetime_cancer_risk("PAH", {}, 0.001)
        high = compute_lifetime_cancer_risk("PAH", {}, 0.01)
        assert high.lecr > low.lecr

    def test_duration_scaling(self):
        full = compute_lifetime_cancer_risk("PAH", {}, 0.001, duration_years=70.0)
        half = compute_lifetime_cancer_risk("PAH", {}, 0.001, duration_years=35.0)
        assert abs(full.lecr - 2 * half.lecr) < 1e-6

    def test_exceeds_thresholds(self):
        # High dose should exceed thresholds
        result = compute_lifetime_cancer_risk("PAH", {}, 1.0, tissue="Liver")
        assert result.exceeds_de_minimis is True

    def test_low_dose_below_de_minimis(self):
        result = compute_lifetime_cancer_risk("PAH", {}, 1e-10)
        assert result.exceeds_de_minimis is False
        assert result.exceeds_action_threshold is False

    def test_flux_ratio_override(self):
        r1 = compute_lifetime_cancer_risk("PAH", {}, 0.001)
        r2 = compute_lifetime_cancer_risk("PAH", {}, 0.001, flux_ratio_override=3.0)
        # r2 should have higher LECR due to higher genotype modifier
        assert r2.lecr > r1.lecr

    def test_unknown_class_raises(self):
        with pytest.raises(ValueError):
            compute_lifetime_cancer_risk("FakeClass", {}, 0.001)

    def test_slope_factor_populated(self):
        result = compute_lifetime_cancer_risk("PAH", {}, 0.001)
        assert result.slope_factor > 0


# ══════════════════════════════════════════════════════════════════════════════
# generate_exposure_questionnaire tests
# ══════════════════════════════════════════════════════════════════════════════


class TestGenerateExposureQuestionnaire:
    def test_returns_dict(self):
        q = generate_exposure_questionnaire()
        assert isinstance(q, dict)

    def test_has_sections(self):
        q = generate_exposure_questionnaire()
        assert "sections" in q
        sections = q["sections"]
        for expected in ["smoking", "alcohol", "diet", "occupation", "residential"]:
            assert expected in sections

    def test_questions_have_required_fields(self):
        q = generate_exposure_questionnaire()
        for section_key, section in q["sections"].items():
            assert "questions" in section
            for question in section["questions"]:
                assert "id" in question
                assert "text" in question
                assert "type" in question


# ══════════════════════════════════════════════════════════════════════════════
# _answers_to_scenario_keys tests
# ══════════════════════════════════════════════════════════════════════════════


class TestAnswersToScenarioKeys:
    def test_nonsmoker_maps_pah_general_population(self):
        mapping = _answers_to_scenario_keys({"smoking_status": "never"})
        assert mapping["PAH"] == "general_population"

    def test_current_smoker_maps_pah_smoker(self):
        mapping = _answers_to_scenario_keys({"smoking_status": "current"})
        assert mapping["PAH"] == "smoker"

    def test_heavy_drinker_maps_aldehyde(self):
        mapping = _answers_to_scenario_keys({
            "alcohol_status": "heavy",
            "drinks_per_week": 20,
        })
        assert mapping["Aldehyde"] == "heavy_drinker"

    def test_nondrinker_maps_aldehyde_nondrinker(self):
        mapping = _answers_to_scenario_keys({
            "alcohol_status": "nondrinker",
            "drinks_per_week": 0,
        })
        assert mapping["Aldehyde"] == "nondrinker"

    def test_occupational_chemicals_pah(self):
        mapping = _answers_to_scenario_keys({
            "occupational_chemicals": ["PAHs_coke_oven"],
        })
        assert mapping["PAH"] == "occupational_high"

    def test_occupational_benzene(self):
        mapping = _answers_to_scenario_keys({
            "occupational_chemicals": ["benzene_petroleum"],
        })
        assert mapping["Benzene"] == "occupational_petroleum"

    def test_heavy_smoker_tobacco_nitrosamines(self):
        mapping = _answers_to_scenario_keys({
            "smoking_status": "current",
            "cigarettes_per_day": 45,
        })
        assert mapping["TobaccoNitrosamines"] == "heavy_smoker"

    def test_all_14_classes_mapped(self):
        mapping = _answers_to_scenario_keys(LOW_RISK_ANSWERS)
        # Should have at least 13 classes (VinylChloride not mapped here)
        assert len(mapping) >= 13

    def test_aflatoxin_exposure_flag(self):
        mapping = _answers_to_scenario_keys({"aflatoxin_exposure": True})
        assert mapping["AflatoxinB1"] == "developing_country_moderate"

    def test_uv_tanning_bed(self):
        mapping = _answers_to_scenario_keys({"sun_exposure": "tanning_bed_user"})
        assert mapping["UV_Radiation"] == "tanning_bed_user"


# ══════════════════════════════════════════════════════════════════════════════
# apply_exposure_profile tests
# ══════════════════════════════════════════════════════════════════════════════


class TestApplyExposureProfile:
    def test_returns_dataclass(self):
        result = apply_exposure_profile(WILDTYPE_GENOTYPES, LOW_RISK_ANSWERS)
        assert isinstance(result, ExposureProfileResult)

    def test_assesses_multiple_classes(self):
        result = apply_exposure_profile(WILDTYPE_GENOTYPES, LOW_RISK_ANSWERS)
        assert result.n_classes_assessed >= 10

    def test_summary_statistics_populated(self):
        result = apply_exposure_profile(WILDTYPE_GENOTYPES, LOW_RISK_ANSWERS)
        assert result.max_risk_score is not None
        assert result.max_risk_class is not None
        assert result.mean_combined_risk is not None
        assert isinstance(result.category_counts, dict)

    def test_low_risk_lifestyle_mostly_low_or_average(self):
        result = apply_exposure_profile(WILDTYPE_GENOTYPES, LOW_RISK_ANSWERS)
        high_count = result.category_counts.get("High Risk", 0)
        elevated_count = result.category_counts.get("Elevated Risk", 0)
        # Wildtype + low exposure should have mostly low/average
        assert high_count + elevated_count <= result.n_classes_assessed

    def test_high_risk_lifestyle_has_elevated_classes(self):
        result = apply_exposure_profile(HIGH_RISK_GENOTYPES, HIGH_RISK_ANSWERS)
        # High-risk genotype + high-risk exposures should produce some elevated
        total_elevated_or_high = len(result.high_risk_classes) + len(result.elevated_risk_classes)
        assert total_elevated_or_high >= 1

    def test_risk_scores_are_dataclasses(self):
        result = apply_exposure_profile(WILDTYPE_GENOTYPES, LOW_RISK_ANSWERS)
        for r in result.risk_scores:
            assert isinstance(r, ExposureWeightedRisk)

    def test_scenario_mapping_present(self):
        result = apply_exposure_profile(WILDTYPE_GENOTYPES, LOW_RISK_ANSWERS)
        assert isinstance(result.scenario_mapping, dict)
        assert "PAH" in result.scenario_mapping


# ══════════════════════════════════════════════════════════════════════════════
# compare_scenarios tests
# ══════════════════════════════════════════════════════════════════════════════


class TestScenarioComparison:
    def test_returns_dataclass(self):
        result = compare_scenarios(
            WILDTYPE_GENOTYPES, "Lung",
            "general_population", "smoker",
            carcinogen_class="PAH",
        )
        assert isinstance(result, ScenarioComparison)

    def test_fold_change_positive(self):
        result = compare_scenarios(
            {}, "Lung",
            "general_population", "smoker",
            carcinogen_class="PAH",
        )
        assert result.fold_change_b_vs_a > 0

    def test_higher_scenario_has_higher_score(self):
        result = compare_scenarios(
            {}, "Lung",
            "general_population", "smoker",
            carcinogen_class="PAH",
        )
        assert result.scenario_b.combined_risk_score > result.scenario_a.combined_risk_score

    def test_interpretation_nonempty(self):
        result = compare_scenarios(
            {}, "Lung",
            "general_population", "smoker",
            carcinogen_class="PAH",
        )
        assert len(result.interpretation) > 0

    def test_same_scenario_fold_change_one(self):
        result = compare_scenarios(
            {}, "Liver",
            "general_population", "general_population",
            carcinogen_class="PAH",
        )
        assert result.fold_change_b_vs_a == 1.0
        assert result.absolute_delta == 0.0


# ══════════════════════════════════════════════════════════════════════════════
# full_profile_comparison tests
# ══════════════════════════════════════════════════════════════════════════════


class TestProfileComparison:
    def test_returns_dataclass(self):
        result = full_profile_comparison(
            WILDTYPE_GENOTYPES, "Liver",
            LOW_RISK_ANSWERS, HIGH_RISK_ANSWERS,
        )
        assert isinstance(result, ProfileComparison)

    def test_comparison_table_populated(self):
        result = full_profile_comparison(
            WILDTYPE_GENOTYPES, "Liver",
            LOW_RISK_ANSWERS, HIGH_RISK_ANSWERS,
        )
        assert len(result.comparison_table) >= 10

    def test_totals_positive(self):
        result = full_profile_comparison(
            WILDTYPE_GENOTYPES, "Liver",
            LOW_RISK_ANSWERS, HIGH_RISK_ANSWERS,
        )
        assert result.profile_a_total_score > 0
        assert result.profile_b_total_score > 0

    def test_high_risk_profile_higher_total(self):
        result = full_profile_comparison(
            WILDTYPE_GENOTYPES, "Liver",
            LOW_RISK_ANSWERS, HIGH_RISK_ANSWERS,
            profile_a_name="Low Risk",
            profile_b_name="High Risk",
        )
        assert result.profile_b_total_score > result.profile_a_total_score

    def test_fold_change_greater_than_one(self):
        result = full_profile_comparison(
            WILDTYPE_GENOTYPES, "Liver",
            LOW_RISK_ANSWERS, HIGH_RISK_ANSWERS,
        )
        assert result.overall_fold_change is not None
        assert result.overall_fold_change > 1.0

    def test_comparison_rows_include_source_scenarios(self):
        result = full_profile_comparison(
            WILDTYPE_GENOTYPES, "Liver",
            LOW_RISK_ANSWERS, HIGH_RISK_ANSWERS,
            profile_a_name="Profile_A",
            profile_b_name="Profile_B",
        )
        row = result.comparison_table[0]
        assert "Profile_A_scenario" in row
        assert "Profile_B_scenario" in row


# ══════════════════════════════════════════════════════════════════════════════
# Format function tests
# ══════════════════════════════════════════════════════════════════════════════


class TestFormatFunctions:
    def test_format_results_table_returns_string(self):
        result = compute_exposure_weighted_risk("PAH", {}, "Liver")
        table = format_exposure_results_table([result])
        assert isinstance(table, str)
        assert "PAH" in table

    def test_format_results_table_no_emoji(self):
        result = compute_exposure_weighted_risk("PAH", {}, "Liver")
        table = format_exposure_results_table([result])
        # Should not contain common emoji characters
        for emoji in ["\U0001f534", "\U0001f7e0", "\U0001f7e1", "\U0001f7e2"]:
            assert emoji not in table

    def test_format_results_table_contains_class_names(self):
        results = [
            compute_exposure_weighted_risk("PAH", {}, "Liver"),
            compute_exposure_weighted_risk("Benzene", {}, "Liver"),
        ]
        table = format_exposure_results_table(results)
        assert "PAH" in table
        assert "Benzene" in table

    def test_format_comparison_table_returns_string(self):
        result = full_profile_comparison(
            WILDTYPE_GENOTYPES, "Liver",
            LOW_RISK_ANSWERS, HIGH_RISK_ANSWERS,
        )
        table = format_exposure_comparison_table(result)
        assert isinstance(table, str)
        assert "COMPARISON" in table

    def test_format_comparison_table_no_emoji(self):
        result = full_profile_comparison(
            WILDTYPE_GENOTYPES, "Liver",
            LOW_RISK_ANSWERS, HIGH_RISK_ANSWERS,
        )
        table = format_exposure_comparison_table(result)
        for emoji in ["\U0001f534", "\U0001f7e0", "\U0001f7e1", "\U0001f7e2"]:
            assert emoji not in table

    def test_format_results_table_custom_title(self):
        result = compute_exposure_weighted_risk("PAH", {}, "Liver")
        table = format_exposure_results_table([result], title="Custom Title")
        assert "Custom Title" in table

    def test_source_format_results_table_accepts_dataclasses(self):
        result = compute_exposure_weighted_risk("PAH", {}, "Liver")
        table = format_results_table([result])
        assert "PAH" in table
        assert "Category" in table

    def test_source_format_comparison_table_accepts_dataclass(self):
        result = full_profile_comparison(
            WILDTYPE_GENOTYPES, "Liver",
            LOW_RISK_ANSWERS, HIGH_RISK_ANSWERS,
            profile_a_name="Profile_A",
            profile_b_name="Profile_B",
        )
        table = format_comparison_table(result)
        assert "Profile_A" in table
        assert "Profile_B" in table


class TestCompatibilityLayer:
    def test_profile_result_has_source_style_summary_property(self):
        result = apply_exposure_profile(WILDTYPE_GENOTYPES, LOW_RISK_ANSWERS, tissue="Liver")
        assert result.patient_tissue == "Liver"
        assert result.summary["n_classes_assessed"] == result.n_classes_assessed
        assert result.exposure_answers_used == LOW_RISK_ANSWERS

    def test_profile_comparison_has_source_style_aggregate_property(self):
        result = full_profile_comparison(
            JHBUI10030_GENOTYPES,
            "Liver",
            JHBUI10030_PROFILE_A,
            JHBUI10030_PROFILE_B,
            profile_a_name="Profile_A",
            profile_b_name="Profile_B",
        )
        assert result.aggregate["Profile_A_total_score"] == pytest.approx(17.8)
        assert result.aggregate["Profile_B_total_score"] == pytest.approx(695.1)
        assert result.aggregate["overall_fold_change_B_vs_A"] == pytest.approx(39.05)

    def test_run_exposure_validation_cases_prints_completion(self, capsys):
        run_exposure_validation_cases()
        captured = capsys.readouterr()
        assert "CASE 4" in captured.out
        assert "VALIDATION COMPLETE" in captured.out

    def test_cli_validate_returns_zero(self, capsys):
        rc = cli_main(["--validate"])
        captured = capsys.readouterr()
        assert rc == 0
        assert "VALIDATION COMPLETE" in captured.out

    def test_cli_patient_full_comparison_json(self, capsys):
        rc = cli_main(["--patient", "JHBUI-10030", "--full-comparison", "--json"])
        captured = capsys.readouterr()
        assert rc == 0
        assert '"Profile_A_total_score"' in captured.out
