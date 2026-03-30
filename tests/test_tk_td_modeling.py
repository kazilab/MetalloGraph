"""Tests for MetalloGraph.tk_td_modeling module."""

import numpy as np
import pytest

from MetalloGraph.tk_td_modeling import (
    ExposureRoute,
    ExposureScenario,
    Species,
    TKParameters,
    TDParameters,
    calculate_daily_intake,
    compare_exposure_scenarios,
    estimate_time_to_target_concentration,
    get_tissue_dose_metrics,
    get_tk_params,
    one_compartment_model,
    predict_biomarker_response,
    two_compartment_model,
)


class TestEnums:
    def test_exposure_route_values(self):
        assert ExposureRoute.INHALATION.value == "inhalation"
        assert ExposureRoute.ORAL.value == "oral"
        assert ExposureRoute.DERMAL.value == "dermal"

    def test_species_values(self):
        assert Species.HUMAN.value == "human"
        assert Species.MOUSE.value == "mouse"
        assert Species.RAT.value == "rat"


class TestTKParameters:
    def test_tk_params_creation(self):
        params = TKParameters(
            metal="Arsenic",
            species=Species.HUMAN,
            oral_bioavailability=0.95,
            inhalation_absorption=0.30,
            dermal_absorption=0.03,
            volume_of_distribution=0.25,
            tissue_partition_coeffs={"liver": 3.0, "kidney": 5.0},
            elimination_rate_constant=0.11,
        )
        assert params.metal == "Arsenic"
        assert params.oral_bioavailability == 0.95


class TestTDParameters:
    def test_td_params_creation(self):
        params = TDParameters(
            endpoint="MDA",
            ec50=0.5,
            emax=3.0,
            hill_coefficient=1.5,
            baseline_response=1.5,
        )
        assert params.endpoint == "MDA"
        assert params.ec50 == 0.5
        assert params.hill_coefficient == 1.5


class TestGetTKParams:
    def test_arsenic_human(self):
        params = get_tk_params("Arsenic", Species.HUMAN)
        assert params is not None
        assert params.metal == "Arsenic"
        assert params.species == Species.HUMAN
        assert params.oral_bioavailability > 0.9

    def test_cadmium_human(self):
        params = get_tk_params("Cadmium", Species.HUMAN)
        assert params is not None
        assert params.oral_bioavailability < 0.1  # Low bioavailability

    def test_lead_human(self):
        params = get_tk_params("Lead", Species.HUMAN)
        assert params is not None
        assert params.half_life_days > 10000  # Long half-life in bone

    def test_unknown_combination(self):
        params = get_tk_params("Unknown", Species.HUMAN)
        assert params is None


class TestOneCompartmentModel:
    def test_basic_simulation(self):
        params = get_tk_params("Arsenic", Species.HUMAN)
        scenario = ExposureScenario(
            route=ExposureRoute.ORAL,
            dose_per_day=0.01,  # mg/day
            duration_days=30,
            body_weight_kg=70,
        )

        results = one_compartment_model(params, scenario)

        assert len(results.time_days) == 1000
        assert len(results.blood_concentration) == 1000
        assert results.auc > 0
        assert results.steady_state_concentration is not None

    def test_inhalation_route(self):
        params = get_tk_params("Arsenic", Species.HUMAN)
        scenario = ExposureScenario(
            route=ExposureRoute.INHALATION,
            dose_per_day=0.001,
            duration_days=30,
            body_weight_kg=70,
        )

        results = one_compartment_model(params, scenario)
        assert results.auc > 0

    def test_different_durations(self):
        params = get_tk_params("Cadmium", Species.HUMAN)

        # Short duration
        scenario_short = ExposureScenario(
            route=ExposureRoute.ORAL,
            dose_per_day=0.01,
            duration_days=7,
            body_weight_kg=70,
        )
        results_short = one_compartment_model(params, scenario_short)

        # Long duration
        scenario_long = ExposureScenario(
            route=ExposureRoute.ORAL,
            dose_per_day=0.01,
            duration_days=365,
            body_weight_kg=70,
        )
        results_long = one_compartment_model(params, scenario_long)

        assert results_long.auc > results_short.auc


class TestTwoCompartmentModel:
    def test_basic_simulation(self):
        params = get_tk_params("Arsenic", Species.HUMAN)
        scenario = ExposureScenario(
            route=ExposureRoute.ORAL,
            dose_per_day=0.01,
            duration_days=30,
            body_weight_kg=70,
        )

        results = two_compartment_model(params, scenario)

        assert len(results.time_days) == 1000
        assert len(results.blood_concentration) == 1000
        assert results.auc > 0

    def test_compartment_parameters(self):
        params = get_tk_params("Lead", Species.HUMAN)
        scenario = ExposureScenario(
            route=ExposureRoute.ORAL,
            dose_per_day=0.05,
            duration_days=60,
            body_weight_kg=70,
        )

        # Different k12, k21 values
        results1 = two_compartment_model(params, scenario, k12=0.5, k21=0.3)
        results2 = two_compartment_model(params, scenario, k12=0.3, k21=0.5)

        assert results1.auc != results2.auc


class TestPredictBiomarkerResponse:
    def test_mda_prediction(self):
        result = predict_biomarker_response("Arsenic", "MDA", 0.5, 30)

        assert result["metal"] == "Arsenic"
        assert result["endpoint"] == "MDA"
        assert "predicted_response" in result
        assert result["fold_change"] > 1.0  # Should increase

    def test_8ohdg_prediction(self):
        result = predict_biomarker_response("Cadmium", "8-OHdG", 0.3, 45)

        assert result["endpoint"] == "8-OHdG"
        assert "predicted_response" in result

    def test_sod_decrease(self):
        result = predict_biomarker_response("Arsenic", "SOD", 0.5, 30)

        # SOD decreases under oxidative stress
        assert result["fold_change"] < 1.0

    def test_unknown_endpoint(self):
        result = predict_biomarker_response("Arsenic", "UNKNOWN", 0.5, 30)
        assert "error" in result


class TestGetTissueDoseMetrics:
    def test_metrics_calculation(self):
        params = get_tk_params("Arsenic", Species.HUMAN)
        scenario = ExposureScenario(
            route=ExposureRoute.ORAL,
            dose_per_day=0.01,
            duration_days=30,
            body_weight_kg=70,
        )

        results = one_compartment_model(params, scenario)
        metrics = get_tissue_dose_metrics(results, "liver")

        assert "error" not in metrics
        assert "cmax" in metrics
        assert "cavg" in metrics
        assert "auc_tissue" in metrics

    def test_unknown_tissue(self):
        params = get_tk_params("Arsenic", Species.HUMAN)
        scenario = ExposureScenario(
            route=ExposureRoute.ORAL,
            dose_per_day=0.01,
            duration_days=30,
            body_weight_kg=70,
        )

        results = one_compartment_model(params, scenario)
        metrics = get_tissue_dose_metrics(results, "unknown_tissue")

        assert "error" in metrics


class TestCalculateDailyIntake:
    def test_inhalation_intake(self):
        dose = calculate_daily_intake(
            metal="Arsenic",
            environmental_concentration=0.01,  # mg/m3
            exposure_route=ExposureRoute.INHALATION,
            inhalation_rate=20,
        )
        assert dose > 0
        # Should be ~0.01 * 20 = 0.2 mg/day

    def test_oral_intake(self):
        dose = calculate_daily_intake(
            metal="Cadmium",
            environmental_concentration=0.005,  # mg/L
            exposure_route=ExposureRoute.ORAL,
            water_intake=2,
        )
        assert dose > 0
        # Should be ~0.005 * 2 = 0.01 mg/day


class TestCompareExposureScenarios:
    def test_scenario_comparison(self):
        scenarios = [
            ExposureScenario(
                route=ExposureRoute.ORAL,
                dose_per_day=0.01,
                duration_days=30,
                body_weight_kg=70,
            ),
            ExposureScenario(
                route=ExposureRoute.INHALATION,
                dose_per_day=0.005,
                duration_days=30,
                body_weight_kg=70,
            ),
        ]

        results = compare_exposure_scenarios("Arsenic", Species.HUMAN, scenarios)

        assert len(results) == 2
        assert all("auc" in r for r in results)
        assert all("cmax_mg_L" in r for r in results)

    def test_single_scenario(self):
        scenarios = [
            ExposureScenario(
                route=ExposureRoute.ORAL,
                dose_per_day=0.01,
                duration_days=30,
                body_weight_kg=70,
            ),
        ]

        results = compare_exposure_scenarios("Arsenic", Species.HUMAN, scenarios)

        assert len(results) == 1
        assert results[0]["route"] == "oral"


class TestEstimateTimeToTarget:
    def test_reachable_target(self):
        scenario = ExposureScenario(
            route=ExposureRoute.ORAL,
            dose_per_day=0.1,  # Higher dose to reach target faster
            duration_days=365,
            body_weight_kg=70,
        )

        time_to_target = estimate_time_to_target_concentration(
            "Arsenic",
            Species.HUMAN,
            scenario,
            target_concentration=0.1,  # mg/L
        )

        assert time_to_target is not None
        assert time_to_target > 0

    def test_extended_simulation(self):
        # Test that simulation extends if needed
        scenario = ExposureScenario(
            route=ExposureRoute.ORAL,
            dose_per_day=0.01,
            duration_days=30,
            body_weight_kg=70,
        )

        time_to_target = estimate_time_to_target_concentration(
            "Arsenic",
            Species.HUMAN,
            scenario,
            target_concentration=0.5,
        )

        # May or may not reach depending on parameters
        if time_to_target is not None:
            assert time_to_target > 0


class TestTKDatabaseCompleteness:
    def test_essential_metals_present(self):
        essential_metals = ["Arsenic", "Cadmium", "Lead", "Mercury", "Chromium", "Nickel"]
        for metal in essential_metals:
            params = get_tk_params(metal, Species.HUMAN)
            assert params is not None, f"Missing TK params for {metal}"

    def test_species_coverage(self):
        # Check that at least human and rat are available for key metals
        for metal in ["Arsenic", "Cadmium", "Lead"]:
            human_params = get_tk_params(metal, Species.HUMAN)
            rat_params = get_tk_params(metal, Species.RAT)
            assert human_params is not None
            assert rat_params is not None
