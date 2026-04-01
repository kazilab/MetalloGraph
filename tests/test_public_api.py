"""Tests for top-level MetalloGraph public API exports."""

from MetalloGraph import (
    CURATION_SOURCE_MANIFEST,
    REFERENCE_KEGG_PATHWAYS,
    ArchitectureInventoryGroup,
    ArchitectureSummary,
    ALLELE_FREQUENCIES,
    ALLOFUS_PGX_GENES,
    ANCESTRY_DISTRIBUTION,
    BASELINE_RISK_SCORES,
    BIGQUERY_SQL,
    CANCER_PHENOTYPES,
    CytoscapeBundle,
    DEFAULT_CONFIG,
    EnzymeInductionProfile,
    EXPOSURE_PROFILES,
    FluxTissueWeightSource,
    GraphMode,
    GraphRepository,
    GraphVisibility,
    InteractionMatrixResult,
    JHBUI10030_GENOTYPES,
    JHBUI10030_PROFILE_A,
    JHBUI10030_PROFILE_B,
    PatientProfileComparison,
    ParticipantRiskSummary,
    PatientRiskProfile,
    PHENOTYPE_SQL,
    PopulationSimulation,
    PopulationSimulationResult,
    REFERENCE_ORS,
    ViewerLayoutMode,
    apply_viewer_filters,
    analyze_genotype_exposure_interactions,
    analyze_gxe_interactions,
    build_androgen_module_engine,
    build_androgen_module_graph,
    build_architecture_figure_data,
    build_cancer_labels,
    build_cytoscape_bundle,
    build_detail_payload,
    build_full_legends_architecture_summary,
    build_full_legends_engine,
    build_full_legends_graph,
    classify_cancer_from_icd10,
    classify_cancer_from_snomed,
    compare_patient_profiles,
    compute_calibration,
    compute_descriptive_stats,
    compute_viewer_positions,
    compute_interaction_matrix,
    compute_population_stats,
    compute_risk_distributions,
    compute_roc_auc,
    create_dash_viewer_app,
    derive_gst_from_wgs,
    enrich_knowledge_graph,
    enzyme_induction_modifier,
    extract_lifestyle_from_surveys,
    filter_knowledge_graph,
    format_comparison_table,
    format_results_table,
    generate_population_report,
    generate_synthetic_cancer_labels,
    generate_synthetic_cohort,
    get_bigquery_sql,
    get_database,
    gsh_depletion_model,
    get_cancer_phenotype_definitions,
    get_phenotype_sql,
    graph_visibility_label,
    identify_critical_interactions,
    launch_dash_viewer,
    load_all_pgx_files,
    load_ancestry_predictions,
    load_cytoscape_bundle,
    load_results,
    load_heavy_metal_reference_graph,
    load_viewer_positions,
    merge_heavy_metal_reference_into,
    normalize_graph_mode,
    normalize_graph_visibility,
    normalize_viewer_layout_mode,
    patient_risk_query,
    paper_architecture_overrides,
    prepare_knowledge_graph,
    parse_pgx_tsv,
    pgx_to_exposograph_genotype,
    render_architecture_figure,
    save_architecture_figure,
    run_exposure_validation_cases,
    run_interaction_validation_cases,
    run_full_validation,
    run_participant_risk,
    run_population_simulation,
    run_synthetic_simulation,
    run_validation_case_1,
    run_validation_case_2,
    run_validation_case_3,
    run_validation_case_4,
    run_validation_cases,
    summarize_risk_profile,
    tissue_weight,
    to_plotly_figure,
    to_plotly_html,
    to_plotly_html_string,
    stratify_by_ancestry,
    validate_against_published_ors,
    write_cytoscape_bundle,
    write_full_legends_exports,
    write_viewer_positions,
)


def test_top_level_mode_exports_are_available():
    assert GraphMode.STRICT.value == "strict"
    assert GraphVisibility.VALIDATED_ONLY.value == "validated_only"
    assert normalize_graph_mode("validated") == GraphMode.STRICT
    assert normalize_graph_visibility("provisional") == GraphVisibility.EXPLORATORY_ONLY
    assert ViewerLayoutMode.PRESET.value == "preset"
    assert normalize_viewer_layout_mode("saved") == ViewerLayoutMode.PRESET


def test_top_level_helper_exports_are_available():
    assert ArchitectureInventoryGroup is not None
    assert ArchitectureSummary is not None
    assert isinstance(CURATION_SOURCE_MANIFEST, dict)
    assert isinstance(REFERENCE_KEGG_PATHWAYS, list)
    assert CytoscapeBundle is not None
    assert callable(filter_knowledge_graph)
    assert callable(graph_visibility_label)
    assert callable(prepare_knowledge_graph)
    assert callable(GraphRepository)
    assert callable(build_cytoscape_bundle)
    assert callable(compute_viewer_positions)
    assert callable(write_cytoscape_bundle)
    assert callable(load_cytoscape_bundle)
    assert callable(write_viewer_positions)
    assert callable(load_viewer_positions)
    assert callable(apply_viewer_filters)
    assert callable(build_detail_payload)
    assert callable(build_androgen_module_graph)
    assert callable(build_androgen_module_engine)
    assert callable(build_full_legends_architecture_summary)
    assert callable(build_full_legends_graph)
    assert callable(build_full_legends_engine)
    assert callable(create_dash_viewer_app)
    assert callable(launch_dash_viewer)
    assert callable(build_architecture_figure_data)
    assert callable(paper_architecture_overrides)
    assert callable(render_architecture_figure)
    assert callable(save_architecture_figure)
    assert callable(to_plotly_figure)
    assert callable(to_plotly_html)
    assert callable(to_plotly_html_string)
    assert callable(write_full_legends_exports)
    assert callable(load_heavy_metal_reference_graph)
    assert callable(merge_heavy_metal_reference_into)
    assert isinstance(BASELINE_RISK_SCORES, dict)
    assert isinstance(EXPOSURE_PROFILES, dict)
    assert isinstance(JHBUI10030_GENOTYPES, dict)
    assert isinstance(JHBUI10030_PROFILE_A, dict)
    assert isinstance(JHBUI10030_PROFILE_B, dict)
    assert EnzymeInductionProfile is not None
    assert InteractionMatrixResult is not None
    assert FluxTissueWeightSource.CURATED.value == "curated"
    assert callable(enzyme_induction_modifier)
    assert callable(gsh_depletion_model)
    assert callable(compute_interaction_matrix)
    assert callable(identify_critical_interactions)
    assert callable(run_interaction_validation_cases)
    assert callable(run_validation_case_1)
    assert callable(run_validation_case_2)
    assert callable(run_validation_case_3)
    assert callable(run_validation_case_4)
    assert isinstance(ALLELE_FREQUENCIES, dict)
    assert isinstance(ALLOFUS_PGX_GENES, dict)
    assert isinstance(ANCESTRY_DISTRIBUTION, dict)
    assert isinstance(BIGQUERY_SQL, dict)
    assert isinstance(CANCER_PHENOTYPES, dict)
    assert isinstance(DEFAULT_CONFIG, dict)
    assert isinstance(PHENOTYPE_SQL, dict)
    assert isinstance(REFERENCE_ORS, dict)
    assert callable(PopulationSimulation)
    assert ParticipantRiskSummary is not None
    assert PopulationSimulationResult is not None
    assert callable(parse_pgx_tsv)
    assert callable(load_all_pgx_files)
    assert callable(pgx_to_exposograph_genotype)
    assert callable(derive_gst_from_wgs)
    assert callable(extract_lifestyle_from_surveys)
    assert callable(load_ancestry_predictions)
    assert callable(get_bigquery_sql)
    assert callable(classify_cancer_from_icd10)
    assert callable(classify_cancer_from_snomed)
    assert callable(build_cancer_labels)
    assert callable(get_phenotype_sql)
    assert callable(generate_synthetic_cohort)
    assert callable(generate_synthetic_cancer_labels)
    assert callable(run_participant_risk)
    assert callable(run_population_simulation)
    assert callable(run_synthetic_simulation)
    assert callable(compute_population_stats)
    assert callable(compute_descriptive_stats)
    assert callable(stratify_by_ancestry)
    assert callable(compute_risk_distributions)
    assert callable(generate_population_report)
    assert callable(analyze_gxe_interactions)
    assert callable(analyze_genotype_exposure_interactions)
    assert callable(validate_against_published_ors)
    assert callable(compute_roc_auc)
    assert callable(compute_calibration)
    assert callable(load_results)
    assert callable(run_full_validation)
    assert callable(get_cancer_phenotype_definitions)
    assert PatientRiskProfile is not None
    assert PatientProfileComparison is not None
    assert callable(patient_risk_query)
    assert callable(summarize_risk_profile)
    assert callable(compare_patient_profiles)
    assert callable(enrich_knowledge_graph)
    assert callable(tissue_weight)
    assert callable(get_database)
    assert callable(format_results_table)
    assert callable(format_comparison_table)
    assert callable(run_exposure_validation_cases)
    assert callable(run_validation_cases)
