"""Tests for MetalloGraph.cross_species module."""

import numpy as np
import pytest

from MetalloGraph.cross_species import (
    AllometricCoefficients,
    ExtrapolationType,
    LifeStage,
    SpeciesCharacteristics,
    UncertaintyFactors,
    adjust_for_life_stage,
    allometric_scale,
    apply_uncertainty_factors,
    calculate_reference_dose,
    compare_species_physiology,
    convert_auc,
    convert_clearance,
    convert_dose_mg_per_kg,
    convert_volume_distribution,
    extrapolate_study_duration,
    get_life_stage_factor,
    get_species_data,
    pediatric_adjustment,
)


class TestLifeStage:
    def test_life_stage_values(self):
        assert LifeStage.FETAL.value == "fetal"
        assert LifeStage.NEONATAL.value == "neonatal"
        assert LifeStage.JUVENILE.value == "juvenile"
        assert LifeStage.ADULT.value == "adult"
        assert LifeStage.ELDERLY.value == "elderly"


class TestExtrapolationType:
    def test_extrapolation_types(self):
        assert ExtrapolationType.DOSE.value == "dose"
        assert ExtrapolationType.CONCENTRATION.value == "concentration"
        assert ExtrapolationType.AUC.value == "auc"


class TestUncertaintyFactors:
    def test_default_values(self):
        ufs = UncertaintyFactors()
        assert ufs.interspecies_uf == 10.0
        assert ufs.intraspecies_uf == 10.0
        assert ufs.total_uf == 100.0

    def test_custom_values(self):
        ufs = UncertaintyFactors(
            interspecies_uf=3.0,
            intraspecies_uf=5.0,
        )
        assert ufs.total_uf == 15.0

    def test_comprehensive_ufs(self):
        ufs = UncertaintyFactors(
            interspecies_uf=10.0,
            intraspecies_uf=10.0,
            subchronic_to_chronic=3.0,
            LOAEL_to_NOAEL=3.0,
        )
        assert ufs.total_uf == 900.0


class TestSpeciesCharacteristics:
    def test_creation(self):
        char = SpeciesCharacteristics(
            species="test",
            body_weight_kg=0.5,
            lifespan_years=3.0,
            lifespan_days=3 * 365,
            heart_rate_bpm=100.0,
            respiratory_rate=60.0,
            cardiac_output_L_min=0.1,
            hepatic_blood_flow_pct=25.0,
            renal_blood_flow_pct=20.0,
            glomerular_filtration_rate_ml_min=5.0,
            basal_metabolic_rate_kcal_day=50.0,
            surface_area_m2=0.05,
            liver_weight_pct=4.0,
            kidney_weight_pct=0.7,
            brain_weight_pct=1.0,
        )
        assert char.species == "test"
        assert char.body_weight_kg == 0.5


class TestGetSpeciesData:
    def test_human_data(self):
        human = get_species_data("human")
        assert human is not None
        assert human.body_weight_kg == 70.0
        assert human.lifespan_years == 80.0

    def test_mouse_data(self):
        mouse = get_species_data("mouse")
        assert mouse is not None
        assert mouse.body_weight_kg == 0.025
        assert mouse.lifespan_years == 2.0

    def test_rat_data(self):
        rat = get_species_data("rat")
        assert rat is not None
        assert rat.body_weight_kg == 0.25

    def test_case_insensitive(self):
        human_lower = get_species_data("human")
        human_upper = get_species_data("HUMAN")
        assert human_lower.body_weight_kg == human_upper.body_weight_kg

    def test_unknown_species(self):
        unknown = get_species_data("unknown")
        assert unknown is None


class TestAllometricScale:
    def test_same_species(self):
        # Scaling to same body weight should give same value
        result = allometric_scale(100.0, 70.0, 70.0, exponent=0.75)
        assert result == 100.0

    def test_mouse_to_human(self):
        # Mouse (0.025 kg) to Human (70 kg)
        result = allometric_scale(1.0, 0.025, 70.0, exponent=0.75)
        # Should scale up significantly
        assert result > 1.0

    def test_different_exponents(self):
        # Surface area scaling (0.67) vs metabolic (0.75)
        value = 1.0
        from_bw = 0.25  # Rat
        to_bw = 70.0  # Human

        surface_scaled = allometric_scale(value, from_bw, to_bw, exponent=0.67)
        metabolic_scaled = allometric_scale(value, from_bw, to_bw, exponent=0.75)

        assert metabolic_scaled > surface_scaled


class TestConvertDose:
    def test_rat_to_human(self):
        result = convert_dose_mg_per_kg(1.0, "rat", "human")

        assert result["from_species"] == "rat"
        assert result["to_species"] == "human"
        assert "recommended_dose_mg_kg_day" in result
        assert len(result["extrapolations"]) >= 3

    def test_mouse_to_human(self):
        result = convert_dose_mg_per_kg(5.0, "mouse", "human")

        assert result["from_species"] == "mouse"
        assert result["to_species"] == "human"
        # Mouse needs higher dose per kg than human
        assert result["recommended_dose_mg_kg_day"] < 5.0

    def test_multiple_approaches(self):
        result = convert_dose_mg_per_kg(1.0, "rat", "human")

        approaches = result["extrapolations"]
        assert "body_weight_scaled" in approaches
        assert "allometric_scaled_0.75" in approaches
        assert "surface_area_scaled" in approaches

    def test_unknown_species(self):
        result = convert_dose_mg_per_kg(1.0, "unknown", "human")
        assert "error" in result


class TestConvertClearance:
    def test_rat_to_human(self):
        result = convert_clearance(1.0, "rat", "human")

        assert result["from_species"] == "rat"
        assert result["to_species"] == "human"
        assert "allometric_scaled_0.75" in result
        assert "linear_scaled" in result

    def test_scaling_direction(self):
        # Rat has higher clearance per kg than human (scaled)
        result = convert_clearance(1.0, "rat", "human")
        allometric = result["allometric_scaled_0.75"]
        linear = result["linear_scaled"]

        # Linear should be larger than allometric for rat to human
        assert linear > allometric


class TestConvertVolumeDistribution:
    def test_rat_to_human(self):
        result = convert_volume_distribution(0.25, "rat", "human")

        assert result["from_species"] == "rat"
        assert result["to_species"] == "human"
        assert "total_volume_scaled" in result
        assert "normalized_per_kg" in result


class TestConvertAUC:
    def test_rat_to_human(self):
        result = convert_auc(10.0, "rat", "human", dose_mg=1.0)

        assert result["from_species"] == "rat"
        assert result["to_species"] == "human"
        assert "scaled_auc" in result
        assert "scale_factor" in result


class TestApplyUncertaintyFactors:
    def test_default_ufs(self):
        ufs = UncertaintyFactors()
        result = apply_uncertainty_factors(100.0, ufs)

        assert result["original_dose"] == 100.0
        assert result["total_uf_applied"] == 100.0
        assert result["adjusted_dose"] == 1.0

    def test_partial_ufs(self):
        ufs = UncertaintyFactors(interspecies_uf=10.0, intraspecies_uf=3.0)
        result = apply_uncertainty_factors(60.0, ufs, apply_interspecies=True, apply_intraspecies=False)

        assert result["total_uf_applied"] == 10.0
        assert result["adjusted_dose"] == 6.0

    def test_comprehensive_application(self):
        ufs = UncertaintyFactors(
            interspecies_uf=10.0,
            intraspecies_uf=10.0,
            subchronic_to_chronic=3.0,
        )
        result = apply_uncertainty_factors(300.0, ufs)

        assert result["total_uf_applied"] == 300.0
        assert result["adjusted_dose"] == 1.0


class TestCalculateReferenceDose:
    def test_from_noael(self):
        result = calculate_reference_dose(
            noael_or_loael=100.0,
            is_loael=False,
        )

        assert result["starting_point"] == "NOAEL"
        assert result["starting_value"] == 100.0
        assert result["reference_dose_mg_kg_day"] == 1.0  # 100 / 100

    def test_from_loael(self):
        result = calculate_reference_dose(
            noael_or_loael=100.0,
            is_loael=True,
        )

        assert result["starting_point"] == "LOAEL"
        # Should have additional UF of 3 for LOAEL to NOAEL
        assert result["uf_breakdown"]["LOAEL_to_NOAEL"] == 3.0
        assert result["total_uf"] == 300.0
        assert abs(result["reference_dose_mg_kg_day"] - (100.0 / 300.0)) < 0.001

    def test_database_completeness_adjustment(self):
        result_complete = calculate_reference_dose(
            noael_or_loael=100.0,
            database_completeness="complete",
        )
        result_partial = calculate_reference_dose(
            noael_or_loael=100.0,
            database_completeness="partial",
        )

        assert result_partial["total_uf"] > result_complete["total_uf"]


class TestLifeStageFactors:
    def test_absorption_factors(self):
        neonatal = get_life_stage_factor("absorption", LifeStage.NEONATAL)
        adult = get_life_stage_factor("absorption", LifeStage.ADULT)

        assert neonatal > adult  # Neonates often absorb more

    def test_metabolism_factors(self):
        juvenile = get_life_stage_factor("metabolism", LifeStage.JUVENILE)
        adult = get_life_stage_factor("metabolism", LifeStage.ADULT)

        assert juvenile < adult  # Children metabolize less efficiently

    def test_unknown_parameter(self):
        factor = get_life_stage_factor("unknown", LifeStage.ADULT)
        assert factor == 1.0


class TestAdjustForLifeStage:
    def test_neonatal_adjustment(self):
        result = adjust_for_life_stage(1.0, LifeStage.NEONATAL)

        assert result["life_stage"] == "neonatal"
        assert "adjustment_factors" in result
        assert "adjusted_dose" in result

    def test_juvenile_vs_adult(self):
        juvenile = adjust_for_life_stage(1.0, LifeStage.JUVENILE)
        adult = adjust_for_life_stage(1.0, LifeStage.ADULT)

        # Juvenile typically has different dosing
        assert juvenile["combined_factor"] != adult["combined_factor"]


class TestPediatricAdjustment:
    def test_infant(self):
        result = pediatric_adjustment(1.0, child_age_months=6)

        assert result["child_age_months"] == 6
        assert result["life_stage"] == "neonatal"
        assert "recommended_dose_mg_kg_day" in result

    def test_toddler(self):
        result = pediatric_adjustment(1.0, child_age_months=18)

        assert result["life_stage"] == "juvenile"

    def test_lead_specific(self):
        result = pediatric_adjustment(1.0, child_age_months=24, metal="lead")

        assert "considerations" in result
        # Children absorb more lead
        assert result["recommended_dose_mg_kg_day"] < 1.0


class TestCompareSpeciesPhysiology:
    def test_basic_comparison(self):
        species_list = ["human", "mouse", "rat"]
        result = compare_species_physiology(species_list)

        assert "comparison" in result
        assert "human" in result["comparison"]
        assert "mouse" in result["comparison"]
        assert "rat" in result["comparison"]

    def test_body_weight_ratios(self):
        result = compare_species_physiology(["human", "mouse"])

        assert "body_weight_ratios" in result
        assert "mouse:human" in result["body_weight_ratios"]


class TestExtrapolateStudyDuration:
    def test_rat_to_human_lifespan(self):
        result = extrapolate_study_duration(
            730, "rat", "human", method="lifespan_fraction"
        )

        assert result["from_species"] == "rat"
        assert result["to_species"] == "human"
        assert result["input_duration_days"] == 730  # 2 years
        assert result["equivalent_years"] > 20  # Should be a significant fraction of human life

    def test_chronic_study(self):
        result = extrapolate_study_duration(
            730, "rat", "human", method="chronic_ratio"
        )

        # Chronic rat study (2 years) should equate to ~70 year human
        assert result["equivalent_years"] >= 70

    def test_different_methods(self):
        duration = 365  # 1 year

        result_lifespan = extrapolate_study_duration(duration, "rat", "human", "lifespan_fraction")
        result_bw = extrapolate_study_duration(duration, "rat", "human", "body_weight")

        assert result_lifespan["equivalent_duration_days"] != result_bw["equivalent_duration_days"]


class TestAllometricCoefficients:
    def test_creation(self):
        coeff = AllometricCoefficients(
            parameter="GFR",
            coefficient_a=4.2,
            exponent_b=0.77,
            units="mL/min",
        )
        assert coeff.parameter == "GFR"
        assert coeff.coefficient_a == 4.2
