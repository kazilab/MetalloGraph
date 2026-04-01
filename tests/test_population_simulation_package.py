"""Smoke tests for the package-based population_simulation layout."""

from __future__ import annotations

import json

import MetalloGraph.population_simulation as population_simulation
from MetalloGraph.population_simulation import _core
from MetalloGraph.population_simulation.allofus_adapter import generate_synthetic_cohort as generate_aou_synthetic_cohort
from MetalloGraph.population_simulation.batch_runner import PopulationSimulation
from MetalloGraph.population_simulation.phenotype_extractor import (
    classify_cancer_from_icd10,
    generate_synthetic_cancer_labels as generate_ehr_synthetic_cancer_labels,
)
from MetalloGraph.population_simulation.population_analysis import (
    generate_population_report,
    load_results,
)
from MetalloGraph.population_simulation.validation_framework import (
    compute_calibration,
    run_full_validation,
)


def test_population_simulation_is_now_a_package():
    assert population_simulation.__file__.endswith("population_simulation/__init__.py")
    assert hasattr(population_simulation, "__path__")
    assert callable(population_simulation.generate_synthetic_cohort)
    assert callable(population_simulation.run_synthetic_simulation)


def test_allofus_synthetic_records_include_package_lifestyle_keys():
    participant = generate_aou_synthetic_cohort(1, seed=7)[0]
    lifestyle = participant["lifestyle"]
    assert "alcohol_moderate" in lifestyle
    assert "occupational_risk" in lifestyle
    assert "occupational_exposure" in lifestyle


def test_allofus_synthetic_records_wrap_core_generator():
    typed_participant = _core.generate_synthetic_cohort(1, seed=19)[0]
    adapter_participant = generate_aou_synthetic_cohort(1, seed=19)[0]

    assert adapter_participant["person_id"] == typed_participant.person_id
    assert adapter_participant["genotypes"] == typed_participant.genotypes
    assert adapter_participant["ancestry_label"] == typed_participant.ancestry_label
    assert adapter_participant["exposure_scenario"] == typed_participant.exposure_scenario


def test_phenotype_synthetic_labels_wrap_core_generator():
    typed_participants = _core.generate_synthetic_cohort(5, seed=23)
    dict_participants = generate_aou_synthetic_cohort(5, seed=23)

    typed_labels = _core.generate_synthetic_cancer_labels(typed_participants, seed=23)
    dict_labels = generate_ehr_synthetic_cancer_labels(dict_participants, seed=23)

    simplified_dict_labels = {
        person_id: {
            "any_cancer": value["any_cancer"],
            "cancer_types": value["cancer_types"],
            "n_cancer_diagnoses": value["n_cancer_diagnoses"],
        }
        for person_id, value in dict_labels.items()
    }
    assert simplified_dict_labels == typed_labels


def test_batch_runner_smoke(tmp_path):
    participants = generate_aou_synthetic_cohort(4, seed=11)
    simulation = PopulationSimulation(
        participants,
        {
            "output_dir": str(tmp_path),
            "max_workers": 1,
            "checkpoint_interval": 1,
        },
    )

    simulation.run(tissue="Liver")
    results = simulation.load_results_from_disk()

    assert len(results) == 4
    assert all("cyp1a1" in row for row in results)
    assert json.loads((tmp_path / "checkpoint.json").read_text())["n_completed"] == 4


def test_analysis_and_validation_smoke(tmp_path):
    participants = generate_aou_synthetic_cohort(6, seed=13)
    simulation = PopulationSimulation(
        participants,
        {
            "output_dir": str(tmp_path),
            "max_workers": 1,
            "checkpoint_interval": 2,
        },
    )
    simulation.run(tissue="Liver")

    results = load_results(str(tmp_path / "results.jsonl"))
    labels = generate_ehr_synthetic_cancer_labels(participants, seed=13)
    report = generate_population_report(results, labels, output_dir=str(tmp_path))
    validation = run_full_validation(results, labels, output_dir=str(tmp_path))
    calibration = compute_calibration(results, labels)

    assert sorted(report) == [
        "ancestry_stratified",
        "descriptive",
        "distributions",
        "interactions",
    ]
    assert sorted(validation) == [
        "calibration",
        "published_or_comparison",
        "roc_auc",
    ]
    assert "bins" in calibration
    assert (tmp_path / "population_analysis.json").exists()
    assert (tmp_path / "validation_results.json").exists()


def test_icd10_classifier_matches_source_behavior():
    assert classify_cancer_from_icd10("C34.1") == ["lung_cancer", "any_cancer"]
