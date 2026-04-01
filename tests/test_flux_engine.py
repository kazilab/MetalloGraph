"""Tests for MetalloGraph.flux_engine module."""

import pytest

from MetalloGraph.flux_engine import (
    CarcinogenClass,
    EnzymeFlux,
    FluxTissueWeightSource,
    FullProfileResult,
    PathwayFluxResult,
    RiskClassification,
    SensitivityResult,
    classify_risk,
    compute_full_profile,
    compute_pathway_flux,
    genotype_modifier,
    get_flux_tissue_weight,
    hill_equation,
    michaelis_menten,
    run_validation_cases,
    sensitivity_analysis,
)


class TestCarcinogenClassEnum:
    def test_all_classes_defined(self):
        assert len(CarcinogenClass) == 7

    def test_string_values(self):
        assert CarcinogenClass.PAH.value == "PAH"
        assert CarcinogenClass.AFLATOXIN.value == "Aflatoxin"
        assert CarcinogenClass.ALDEHYDE.value == "Aldehyde"
        assert CarcinogenClass.NITROSAMINE.value == "Nitrosamine"
        assert CarcinogenClass.NDMA.value == "NDMA"
        assert CarcinogenClass.HCA.value == "HCA"
        assert CarcinogenClass.BENZENE.value == "Benzene"

    def test_string_conversion(self):
        assert str(CarcinogenClass.PAH) == "CarcinogenClass.PAH"


class TestRiskClassificationEnum:
    def test_all_tiers_defined(self):
        assert len(RiskClassification) == 6

    def test_values(self):
        assert RiskClassification.PROTECTIVE.value == "PROTECTIVE"
        assert RiskClassification.INSUFFICIENT_DATA.value == "INSUFFICIENT_DATA"


class TestFluxTissueWeightSourceEnum:
    def test_values(self):
        assert FluxTissueWeightSource.CURATED.value == "curated"
        assert FluxTissueWeightSource.GTEX.value == "gtex"


class TestMichaelisMenten:
    def test_zero_substrate(self):
        assert michaelis_menten(0.0, 100.0, 10.0) == 0.0

    def test_normal_calculation(self):
        # v = 100 * 10 / (10 + 10) = 50
        result = michaelis_menten(10.0, 100.0, 10.0)
        assert abs(result - 50.0) < 0.001

    def test_high_substrate_approaches_vmax(self):
        # At S >> Km, v approaches Vmax
        result = michaelis_menten(10000.0, 100.0, 10.0)
        assert result > 99.0

    def test_at_km_gives_half_vmax(self):
        # v = Vmax * Km / (Km + Km) = Vmax / 2
        result = michaelis_menten(10.0, 100.0, 10.0)
        assert abs(result - 50.0) < 0.001

    def test_negative_km_raises(self):
        with pytest.raises(ValueError, match="Km must be positive"):
            michaelis_menten(1.0, 100.0, -1.0)

    def test_zero_km_raises(self):
        with pytest.raises(ValueError, match="Km must be positive"):
            michaelis_menten(1.0, 100.0, 0.0)

    def test_negative_substrate_raises(self):
        with pytest.raises(ValueError, match="cannot be negative"):
            michaelis_menten(-1.0, 100.0, 10.0)


class TestHillEquation:
    def test_n_equals_1_matches_mm(self):
        mm = michaelis_menten(5.0, 100.0, 10.0)
        hill = hill_equation(5.0, 100.0, 10.0, 1.0)
        assert abs(mm - hill) < 0.001

    def test_cooperative_behavior(self):
        # With n=2, sigmoidal curve is steeper around K50
        v_low = hill_equation(2.0, 100.0, 10.0, 2.0)
        v_at_k50 = hill_equation(10.0, 100.0, 10.0, 2.0)
        v_high = hill_equation(50.0, 100.0, 10.0, 2.0)
        assert v_low < v_at_k50 < v_high
        assert abs(v_at_k50 - 50.0) < 0.001  # At K50, v = Vmax/2

    def test_zero_substrate(self):
        assert hill_equation(0.0, 100.0, 10.0, 2.0) == 0.0

    def test_negative_k50_raises(self):
        with pytest.raises(ValueError, match="K50 must be positive"):
            hill_equation(1.0, 100.0, -1.0, 2.0)

    def test_negative_n_raises(self):
        with pytest.raises(ValueError, match="Hill coefficient"):
            hill_equation(1.0, 100.0, 10.0, -1.0)

    def test_negative_substrate_raises(self):
        with pytest.raises(ValueError, match="cannot be negative"):
            hill_equation(-1.0, 100.0, 10.0, 2.0)


class TestGenotypeModifier:
    def test_standard_scale(self):
        assert genotype_modifier("PM", "CYP1A1") == 0.0
        assert genotype_modifier("IM", "CYP1A1") == 0.5
        assert genotype_modifier("NM", "CYP1A1") == 1.0
        assert genotype_modifier("RM", "CYP1A1") == 1.5
        assert genotype_modifier("UM", "CYP1A1") == 2.0

    def test_case_insensitive(self):
        assert genotype_modifier("nm", "CYP1A1") == 1.0
        assert genotype_modifier("Nm", "CYP1A1") == 1.0

    def test_aldh2_heterozygote(self):
        result = genotype_modifier("*1/*2", "ALDH2")
        assert result == 0.25

    def test_aldh2_homozygous_variant(self):
        result = genotype_modifier("*2/*2", "ALDH2")
        assert result < 0.01  # near zero

    def test_gstm1_null(self):
        assert genotype_modifier("null", "GSTM1") == 0.0
        assert genotype_modifier("null/null", "GSTM1") == 0.0

    def test_gstt1_null(self):
        assert genotype_modifier("null", "GSTT1") == 0.0

    def test_wildtype_aliases(self):
        assert genotype_modifier("wildtype", "CYP1A1") == 1.0
        assert genotype_modifier("wt", "CYP1A1") == 1.0
        assert genotype_modifier("*1/*1", "CYP1A1") == 1.0

    def test_copy_number_active_aliases(self):
        assert genotype_modifier("present", "GSTM1") == 1.0
        assert genotype_modifier("active", "GSTT1") == 1.0

    def test_extension_cohort_aliases(self):
        assert genotype_modifier("*1/*2A", "CYP1A1") == 1.25
        assert genotype_modifier("*2A/*2A", "CYP1A1") == 1.5
        assert genotype_modifier("UM_c1c1", "CYP2E1") == 1.4

    def test_unrecognized_warns_and_defaults(self):
        with pytest.warns(match="Unrecognized diplotype"):
            result = genotype_modifier("unknown_thing", "CYP1A1")
        assert result == 1.0

    def test_numeric_string(self):
        assert genotype_modifier("0.75", "CYP1A1") == 0.75


class TestFluxTissueWeight:
    def test_known_gene_liver(self):
        w = get_flux_tissue_weight("CYP1A2", "Liver")
        assert 0.0 <= w <= 1.0
        # CYP1A2 is liver-dominant
        assert w > 0.8

    def test_known_gene_lung(self):
        w = get_flux_tissue_weight("CYP1A1", "Lung")
        assert 0.0 <= w <= 1.0
        assert w > 0.1  # expressed in lung

    def test_unknown_gene_returns_default(self):
        w = get_flux_tissue_weight("FAKE_GENE_XYZ", "Liver")
        assert w == 0.5

    def test_non_gtex_tissue_falls_back(self):
        # "stomach" is not in GTEx but is in kinetic_parameters.json for ADH1B
        w = get_flux_tissue_weight("ADH1B", "stomach")
        assert 0.0 < w <= 1.0

    def test_tissue_alias_normalization(self):
        w1 = get_flux_tissue_weight("CYP2E1", "liver")
        w2 = get_flux_tissue_weight("CYP2E1", "Liver")
        w3 = get_flux_tissue_weight("CYP2E1", "hepatic")
        assert w1 == w2
        assert w1 == w3

    def test_gene_in_json_not_in_gtex_tissue(self):
        # ALDH2 in kinetic_parameters.json has "heart" tissue
        w = get_flux_tissue_weight("ALDH2", "heart")
        assert w == 0.8  # from kinetic_parameters.json

    def test_curated_default_matches_source_flux_model(self):
        assert get_flux_tissue_weight("CYP1A1", "Lung") == 1.0
        assert get_flux_tissue_weight("GSTM1", "Lung") == 0.5

    def test_explicit_gtex_mode_uses_quantitative_weights(self):
        from MetalloGraph.tissue_subgraphs import get_tissue_weights

        gtex_weights = get_tissue_weights("Lung")
        assert abs(
            get_flux_tissue_weight("CYP1A1", "Lung", tissue_weight_source="gtex")
            - gtex_weights["CYP1A1"]
        ) < 0.001

    def test_invalid_tissue_weight_source_raises(self):
        with pytest.raises(ValueError, match="Unknown tissue_weight_source"):
            get_flux_tissue_weight("CYP1A1", "Lung", tissue_weight_source="bogus")


class TestClassifyRisk:
    def test_protective(self):
        assert classify_risk(0.1) == RiskClassification.PROTECTIVE
        assert classify_risk(0.49) == RiskClassification.PROTECTIVE

    def test_low(self):
        assert classify_risk(0.5) == RiskClassification.LOW
        assert classify_risk(0.99) == RiskClassification.LOW

    def test_moderate(self):
        assert classify_risk(1.0) == RiskClassification.MODERATE
        assert classify_risk(1.99) == RiskClassification.MODERATE

    def test_elevated(self):
        assert classify_risk(2.0) == RiskClassification.ELEVATED
        assert classify_risk(4.99) == RiskClassification.ELEVATED

    def test_high(self):
        assert classify_risk(5.0) == RiskClassification.HIGH
        assert classify_risk(999.0) == RiskClassification.HIGH


class TestDataLoading:
    def test_kinetic_params_loads(self):
        from MetalloGraph.flux_engine import _load_kinetic_params

        data = _load_kinetic_params()
        assert isinstance(data, dict)
        assert "metadata" in data
        assert "carcinogen_classes" in data
        assert "genotype_modifiers" in data
        assert "tissue_expression_weights" in data

    def test_cache_returns_same_object(self):
        from MetalloGraph.flux_engine import _load_kinetic_params

        d1 = _load_kinetic_params()
        d2 = _load_kinetic_params()
        assert d1 is d2

    def test_all_carcinogen_classes_in_json(self):
        from MetalloGraph.flux_engine import _load_kinetic_params

        data = _load_kinetic_params()
        classes = data["carcinogen_classes"]
        for cc in ["PAH", "Aflatoxin", "Aldehyde", "Nitrosamine", "NDMA", "HCA", "Benzene"]:
            assert cc in classes, f"{cc} missing from kinetic_parameters.json"

    def test_exposure_defaults_present(self):
        from MetalloGraph.flux_engine import _load_kinetic_params

        data = _load_kinetic_params()
        defaults = data["metadata"]["exposure_defaults_uM"]
        assert "BaP" in defaults
        assert "AFB1" in defaults
        assert "acetaldehyde" in defaults


class TestComputePathwayFlux:
    def test_pah_returns_result(self):
        result = compute_pathway_flux("PAH", {"CYP1A1": "NM"}, "Lung")
        assert isinstance(result, PathwayFluxResult)
        assert result.carcinogen_class == "PAH"
        assert result.tissue == "Lung"
        assert result.total_activation > 0
        assert result.total_detox > 0
        assert result.net_ratio > 0
        assert isinstance(result.risk_classification, RiskClassification)

    def test_aflatoxin_returns_result(self):
        result = compute_pathway_flux("Aflatoxin", {}, "Liver")
        assert isinstance(result, PathwayFluxResult)
        assert result.total_activation > 0

    def test_aldehyde_returns_result(self):
        result = compute_pathway_flux("Aldehyde", {"ALDH2": "*1/*1"}, "Liver")
        assert isinstance(result, PathwayFluxResult)
        assert result.total_detox > 0

    def test_nitrosamine_returns_result(self):
        result = compute_pathway_flux("Nitrosamine", {}, "Lung")
        assert isinstance(result, PathwayFluxResult)
        assert result.total_activation > 0

    def test_ndma_returns_result(self):
        result = compute_pathway_flux("NDMA", {}, "Liver")
        assert isinstance(result, PathwayFluxResult)

    def test_hca_returns_result(self):
        result = compute_pathway_flux("HCA", {}, "Liver")
        assert isinstance(result, PathwayFluxResult)

    def test_benzene_returns_result(self):
        result = compute_pathway_flux("Benzene", {}, "Liver")
        assert isinstance(result, PathwayFluxResult)

    def test_unsupported_class_returns_insufficient_data(self):
        result = compute_pathway_flux("UnknownCarcinogen", {}, "Liver")
        assert result.risk_classification == RiskClassification.INSUFFICIENT_DATA
        assert len(result.warnings) > 0

    def test_enum_input_works(self):
        result = compute_pathway_flux(CarcinogenClass.PAH, {}, "Lung")
        assert result.carcinogen_class == "PAH"

    def test_result_records_weight_source(self):
        result = compute_pathway_flux("PAH", {}, "Lung")
        assert result.tissue_weight_source == FluxTissueWeightSource.CURATED

    def test_activation_enzymes_are_dataclasses(self):
        result = compute_pathway_flux("PAH", {}, "Lung")
        assert len(result.activation_enzymes) > 0
        for e in result.activation_enzymes:
            assert isinstance(e, EnzymeFlux)
            assert e.enzyme
            assert e.flux >= 0

    def test_custom_concentration(self):
        r1 = compute_pathway_flux("PAH", {}, "Lung", substrate_conc_uM=0.01)
        r2 = compute_pathway_flux("PAH", {}, "Lung", substrate_conc_uM=1.0)
        # Higher substrate -> higher activation
        assert r2.total_activation > r1.total_activation


class TestPAHFluxBiology:
    def test_gstm1_null_elevates_ratio(self):
        baseline = compute_pathway_flux(
            "PAH",
            {"CYP1A1": "NM", "GSTM1": "NM", "GSTP1": "NM", "CYP1B1": "NM", "EPHX1": "NM"},
            "Lung", 0.1,
        )
        gstm1_null = compute_pathway_flux(
            "PAH",
            {"CYP1A1": "NM", "GSTM1": "null", "GSTP1": "NM", "CYP1B1": "NM", "EPHX1": "NM"},
            "Lung", 0.1,
        )
        assert gstm1_null.net_ratio > baseline.net_ratio

    def test_cyp1a1_um_increases_activation(self):
        nm = compute_pathway_flux("PAH", {"CYP1A1": "NM"}, "Lung", 0.1)
        um = compute_pathway_flux("PAH", {"CYP1A1": "UM"}, "Lung", 0.1)
        assert um.total_activation > nm.total_activation

    def test_lung_vs_liver_tissue_difference(self):
        lung = compute_pathway_flux("PAH", {}, "Lung", 0.1)
        liver = compute_pathway_flux("PAH", {}, "Liver", 0.1)
        # CYP1A1 is lung-dominant, so lung activation should differ from liver
        assert lung.total_activation != liver.total_activation

    def test_um_cyp1a1_gstm1_null_high_risk(self):
        result = compute_pathway_flux(
            "PAH",
            {"CYP1A1": "UM", "GSTM1": "null", "CYP1B1": "NM", "GSTP1": "NM", "EPHX1": "NM"},
            "Lung", 0.1,
        )
        assert result.risk_classification == RiskClassification.HIGH
        assert result.net_ratio > 5.0

    def test_source_parity_gstm1_null_case(self):
        result = compute_pathway_flux(
            "PAH",
            {"CYP1A1": "NM", "GSTM1": "null", "GSTP1": "NM", "CYP1B1": "NM", "EPHX1": "NM"},
            "Lung",
            0.1,
        )
        assert result.risk_classification == RiskClassification.HIGH
        assert abs(result.net_ratio - 7.5198) < 0.001

    def test_gtex_mode_changes_lung_pah_weighting_explicitly(self):
        curated = compute_pathway_flux(
            "PAH",
            {"CYP1A1": "NM", "GSTM1": "null", "GSTP1": "NM", "CYP1B1": "NM", "EPHX1": "NM"},
            "Lung",
            0.1,
        )
        gtex = compute_pathway_flux(
            "PAH",
            {"CYP1A1": "NM", "GSTM1": "null", "GSTP1": "NM", "CYP1B1": "NM", "EPHX1": "NM"},
            "Lung",
            0.1,
            tissue_weight_source="gtex",
        )
        assert curated.net_ratio > gtex.net_ratio
        assert gtex.tissue_weight_source == FluxTissueWeightSource.GTEX


class TestAldehydeFluxBiology:
    def test_aldh2_heterozygote_reduces_detox(self):
        wt = compute_pathway_flux(
            "Aldehyde", {"ALDH2": "*1/*1", "ALDH1A1": "NM", "ADH1B": "*1/*1"},
            "Liver", 10.0,
        )
        het = compute_pathway_flux(
            "Aldehyde", {"ALDH2": "*1/*2", "ALDH1A1": "NM", "ADH1B": "*1/*1"},
            "Liver", 10.0,
        )
        # Heterozygote should have lower detox flux
        assert het.total_detox < wt.total_detox
        # ALDH2-specific should be ~75% reduced
        wt_aldh2 = [e for e in wt.detox_enzymes if e.enzyme == "ALDH2"][0]
        het_aldh2 = [e for e in het.detox_enzymes if e.enzyme == "ALDH2"][0]
        reduction = 1 - het_aldh2.flux / wt_aldh2.flux
        assert abs(reduction - 0.75) < 0.01

    def test_aldh2_homozygous_variant_near_zero(self):
        result = compute_pathway_flux(
            "Aldehyde", {"ALDH2": "*2/*2", "ALDH1A1": "NM", "ADH1B": "*1/*1"},
            "Liver", 10.0,
        )
        aldh2_flux = [e for e in result.detox_enzymes if e.enzyme == "ALDH2"][0]
        # *2/*2 has dramatically reduced flux (uses variant Km/Vmax parameters)
        assert aldh2_flux.flux < 0.02

    def test_aldh2_wt_has_high_clearance(self):
        result = compute_pathway_flux(
            "Aldehyde", {"ALDH2": "*1/*1"}, "Liver", 10.0,
        )
        assert result.total_detox > 0


class TestComputeFullProfile:
    def test_returns_full_profile_result(self):
        result = compute_full_profile({"CYP1A1": "NM"}, "Liver")
        assert isinstance(result, FullProfileResult)
        assert result.tissue == "Liver"
        assert result.total_classes_modeled == 7
        assert result.tissue_weight_source == FluxTissueWeightSource.CURATED

    def test_all_seven_classes_present(self):
        result = compute_full_profile({}, "Liver")
        expected = {"PAH", "Aflatoxin", "Aldehyde", "Nitrosamine", "NDMA", "HCA", "Benzene"}
        assert set(result.per_class_results.keys()) == expected

    def test_each_class_has_pathway_result(self):
        result = compute_full_profile({}, "Lung")
        for cls, pr in result.per_class_results.items():
            assert isinstance(pr, PathwayFluxResult), f"{cls} not a PathwayFluxResult"

    def test_summary_classification(self):
        result = compute_full_profile({}, "Liver")
        assert isinstance(result.elevated_or_high_risk_classes, list)
        assert isinstance(result.moderate_risk_classes, list)

    def test_exposure_profile_override(self):
        r1 = compute_full_profile({}, "Liver")
        r2 = compute_full_profile({}, "Liver", exposure_profile={"PAH": 10.0})
        # High PAH concentration should change the PAH result
        assert r2.per_class_results["PAH"].substrate_concentration_uM == 10.0
        assert r2.per_class_results["PAH"].total_activation > r1.per_class_results["PAH"].total_activation


class TestSensitivityAnalysis:
    def test_returns_sensitivity_result(self):
        result = sensitivity_analysis("PAH", "GSTM1", "Lung", 0.1)
        assert isinstance(result, SensitivityResult)
        assert result.carcinogen_class == "PAH"
        assert result.gene_varied == "GSTM1"
        assert result.tissue == "Lung"
        assert result.tissue_weight_source == FluxTissueWeightSource.CURATED

    def test_gstm1_sweep(self):
        result = sensitivity_analysis("PAH", "GSTM1", "Lung", 0.1)
        assert "null" in result.results_by_phenotype
        assert "NM" in result.results_by_phenotype
        # null should have higher ratio than NM
        null_ratio = result.results_by_phenotype["null"]["net_ratio"]
        nm_ratio = result.results_by_phenotype["NM"]["net_ratio"]
        assert null_ratio > nm_ratio

    def test_aldh2_sweep(self):
        result = sensitivity_analysis("Aldehyde", "ALDH2", "Liver", 10.0)
        assert "*1/*1" in result.results_by_phenotype
        assert "*1/*2" in result.results_by_phenotype
        assert "*2/*2" in result.results_by_phenotype

    def test_fold_change_computed(self):
        result = sensitivity_analysis("PAH", "CYP1A1", "Lung", 0.1)
        for pt, data in result.results_by_phenotype.items():
            assert "fold_change_from_NM" in data

    def test_max_fold_change(self):
        result = sensitivity_analysis("PAH", "CYP1A1", "Lung", 0.1)
        assert result.max_fold_change is not None
        assert result.max_fold_change >= 1.0

    def test_enum_input(self):
        result = sensitivity_analysis(CarcinogenClass.PAH, "GSTM1", "Lung")
        assert result.carcinogen_class == "PAH"


class TestGTExIntegration:
    def test_gtex_weight_used_for_liver_when_requested(self):
        from MetalloGraph.tissue_subgraphs import get_tissue_weights

        gtex_weights = get_tissue_weights("Liver")
        flux_weight = get_flux_tissue_weight("CYP1A2", "Liver", tissue_weight_source="gtex")
        # Should match GTEx weight
        assert abs(flux_weight - gtex_weights["CYP1A2"]) < 0.001

    def test_fallback_for_non_gtex_tissue(self):
        # "heart" is not in GTEx; should use kinetic_parameters.json
        w = get_flux_tissue_weight("ALDH2", "heart")
        assert w > 0  # kinetic_parameters.json has ALDH2 heart = 0.8

    def test_pah_flux_uses_gtex_in_lung_when_requested(self):
        from MetalloGraph.tissue_subgraphs import get_tissue_weights

        gtex = get_tissue_weights("Lung")
        result = compute_pathway_flux(
            "PAH",
            {"CYP1A1": "NM"},
            "Lung",
            0.1,
            tissue_weight_source="gtex",
        )
        cyp1a1_enzyme = [e for e in result.activation_enzymes if e.enzyme == "CYP1A1"][0]
        # Tissue weight should match GTEx
        assert abs(cyp1a1_enzyme.tissue_weight - gtex["CYP1A1"]) < 0.001


class TestValidationCLIHelpers:
    def test_run_validation_cases_prints_summary(self, capsys):
        run_validation_cases()
        output = capsys.readouterr().out
        assert "Validation complete." in output
        assert "Tissue weights: curated" in output


class TestWarnings:
    def test_estimated_params_warning(self):
        # Nitrosamine has estimated NNAL_reduction
        result = compute_pathway_flux("Nitrosamine", {}, "Lung")
        assert "ESTIMATED_PARAMS" in result.warnings

    def test_pah_no_estimated_warning(self):
        # PAH uses moderate/high confidence only
        result = compute_pathway_flux(
            "PAH",
            {"CYP1A1": "NM", "CYP1B1": "NM", "GSTM1": "NM", "GSTP1": "NM", "EPHX1": "NM"},
            "Lung",
        )
        assert "ESTIMATED_PARAMS" not in result.warnings
