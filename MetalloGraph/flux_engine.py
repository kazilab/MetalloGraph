"""Quantitative metabolic flux modeling engine.

Computes carcinogen activation and detoxification fluxes using published
enzyme kinetic parameters (Michaelis-Menten / Hill equation) with genotype
and tissue expression modifiers.  Produces net flux ratios interpretable
as individualized cancer-risk indicators.

Data source: ``kinetic_parameters.json`` in ``MetalloGraph/data/``.
"""

from __future__ import annotations

import argparse
import json
import sys
import warnings
from dataclasses import asdict, dataclass, field
from enum import Enum
from pathlib import Path
from typing import Any


# ── Enums ──────────────────────────────────────────────────────────────────


class CarcinogenClass(str, Enum):
    """Supported carcinogen classes for quantitative flux modeling."""

    PAH = "PAH"
    AFLATOXIN = "Aflatoxin"
    ALDEHYDE = "Aldehyde"
    NITROSAMINE = "Nitrosamine"
    NDMA = "NDMA"
    HCA = "HCA"
    BENZENE = "Benzene"


class RiskClassification(str, Enum):
    """Risk tier derived from activation / detoxification net ratio."""

    PROTECTIVE = "PROTECTIVE"
    LOW = "LOW"
    MODERATE = "MODERATE"
    ELEVATED = "ELEVATED"
    HIGH = "HIGH"
    INSUFFICIENT_DATA = "INSUFFICIENT_DATA"


class FluxTissueWeightSource(str, Enum):
    """Source used for tissue expression weights in flux calculations."""

    CURATED = "curated"
    GTEX = "gtex"


# ── Dataclasses ────────────────────────────────────────────────────────────


@dataclass
class EnzymeFlux:
    """Flux result for a single enzyme in a pathway."""

    enzyme: str
    flux: float
    genotype_modifier: float
    tissue_weight: float
    confidence: str
    fraction: float = 0.0
    kinetics: str = "michaelis_menten"
    note: str = ""


@dataclass
class PathwayFluxResult:
    """Result of pathway flux computation for one carcinogen class."""

    carcinogen_class: str
    tissue: str
    substrate_concentration_uM: float
    genotypes_used: dict[str, str]
    activation_enzymes: list[EnzymeFlux]
    detox_enzymes: list[EnzymeFlux]
    total_activation: float
    total_detox: float
    net_ratio: float
    risk_classification: RiskClassification
    tissue_weight_source: FluxTissueWeightSource
    unit_note: str = ""
    warnings: list[str] = field(default_factory=list)


@dataclass
class FullProfileResult:
    """Result of computing flux across all carcinogen classes."""

    tissue: str
    genotypes: dict[str, str]
    per_class_results: dict[str, PathwayFluxResult]
    elevated_or_high_risk_classes: list[str]
    moderate_risk_classes: list[str]
    total_classes_modeled: int
    tissue_weight_source: FluxTissueWeightSource


@dataclass
class SensitivityResult:
    """Result of single-gene sensitivity analysis."""

    carcinogen_class: str
    gene_varied: str
    tissue: str
    baseline_ratio: float
    results_by_phenotype: dict[str, dict[str, Any]]
    max_fold_change: float | None
    tissue_weight_source: FluxTissueWeightSource


# ── Data loading (lazy cache) ──────────────────────────────────────────────

_KINETIC_PARAMS_FILE = Path(__file__).parent / "data" / "kinetic_parameters.json"
_KINETIC_CACHE: dict | None = None


def _load_kinetic_params() -> dict:
    """Lazy-load and cache the kinetic parameters JSON."""
    global _KINETIC_CACHE
    if _KINETIC_CACHE is None:
        if not _KINETIC_PARAMS_FILE.exists():
            raise FileNotFoundError(
                f"Kinetic parameters not found at {_KINETIC_PARAMS_FILE}. "
                "Ensure kinetic_parameters.json is in the data/ directory."
            )
        with open(_KINETIC_PARAMS_FILE, "r") as fh:
            _KINETIC_CACHE = json.load(fh)
    return _KINETIC_CACHE


# ── Core kinetic equations ─────────────────────────────────────────────────


def michaelis_menten(S: float, Vmax: float, Km: float) -> float:
    """Calculate reaction velocity using Michaelis-Menten kinetics.

    v = Vmax * S / (Km + S)

    Args:
        S: Substrate concentration (uM).
        Vmax: Maximum velocity.
        Km: Michaelis constant (uM).

    Returns:
        Reaction velocity in same units as *Vmax*.
    """
    if Km <= 0:
        raise ValueError(f"Km must be positive, got {Km}")
    if S < 0:
        raise ValueError(f"Substrate concentration cannot be negative, got {S}")
    return Vmax * S / (Km + S)


def hill_equation(S: float, Vmax: float, K50: float, n: float) -> float:
    """Calculate reaction velocity using Hill (cooperative) kinetics.

    v = Vmax * S^n / (K50^n + S^n)

    Args:
        S: Substrate concentration (uM).
        Vmax: Maximum velocity.
        K50: Half-maximal concentration (uM).
        n: Hill coefficient (n=1 reduces to Michaelis-Menten).

    Returns:
        Reaction velocity in same units as *Vmax*.
    """
    if K50 <= 0:
        raise ValueError(f"K50 must be positive, got {K50}")
    if n <= 0:
        raise ValueError(f"Hill coefficient n must be positive, got {n}")
    if S < 0:
        raise ValueError(f"Substrate concentration cannot be negative, got {S}")
    Sn = S ** n
    K50n = K50 ** n
    return Vmax * Sn / (K50n + Sn)


# ── Modifier functions ─────────────────────────────────────────────────────


def genotype_modifier(diplotype: str, gene: str) -> float:
    """Return Vmax scaling factor (0.0-2.0) based on metaboliser phenotype.

    Standard scale: PM=0.0, IM=0.5, NM=1.0, RM=1.5, UM=2.0.
    Special cases for ALDH2 heterozygotes, GSTM1/GSTT1 copy-number states,
    and cohort-specific CYP aliases used by the extension modules.

    Args:
        diplotype: Phenotype label (for example ``"NM"``, ``"null"``,
            or ``"*1/*2"``).
        gene: Gene name (for example ``"GSTM1"`` or ``"ALDH2"``).

    Returns:
        Scaling factor between 0.0 and 2.0.
    """
    params = _load_kinetic_params()
    special = params["genotype_modifiers"]["special_cases"]
    std = params["genotype_modifiers"]["standard_scale"]

    diplotype_lower = diplotype.lower().strip()
    gene_upper = gene.upper().strip()

    # Special cases
    if gene_upper == "ALDH2" and diplotype in ("*1/*2", "heterozygote"):
        return special["ALDH2_star1_star2"]["activity_fraction"]

    if gene_upper == "ALDH2" and diplotype in ("*2/*2", "PM_ALDH2"):
        return special.get("ALDH2_star2_homozygous", {}).get(
            "activity_fraction", 0.001
        )

    if gene_upper == "GSTM1" and diplotype_lower in (
        "null",
        "null/null",
        "deletion",
        "deleted",
        "0",
    ):
        return 0.0

    if gene_upper == "GSTT1" and diplotype_lower in (
        "null",
        "null/null",
        "deletion",
        "deleted",
        "0",
    ):
        return 0.0

    if gene_upper in {"GSTM1", "GSTT1"} and diplotype_lower in (
        "present",
        "active",
        "wt",
        "wildtype",
        "*1/*1",
        "1/1",
    ):
        return 1.0

    # Extension cohort aliases.
    if gene_upper == "CYP2E1" and diplotype_lower in ("um_c1c1", "*1c/*1c", "c1/c1"):
        # Source interaction model defines CYP2E1*1C/*1C as a 140% activity state.
        return 1.4

    if gene_upper == "CYP1A1":
        if diplotype_lower in ("*1/*2a", "*1/2a", "wt/*2a", "*2a carrier"):
            # CYP1A1*2A is an inducibility/risk allele rather than a well-calibrated
            # kinetic phenotype, so use a conservative step-up above NM.
            return 1.25
        if diplotype_lower in ("*2a/*2a", "2a/2a"):
            return 1.5

    # Standard phenotype scale
    phenotype_map = {
        "pm": std["PM"],
        "poor": std["PM"],
        "im": std["IM"],
        "intermediate": std["IM"],
        "nm": std["NM"],
        "normal": std["NM"],
        "wt": std["NM"],
        "wildtype": std["NM"],
        "*1/*1": std["NM"],
        "rm": std["RM"],
        "rapid": std["RM"],
        "um": std["UM"],
        "ultrarapid": std["UM"],
        "null": std["PM"],
        "0/0": 0.0,
    }

    key = diplotype_lower
    if key in phenotype_map:
        return phenotype_map[key]

    # Try numeric
    try:
        val = float(diplotype)
        if 0.0 <= val <= 2.0:
            return val
    except (ValueError, TypeError):
        pass

    warnings.warn(
        f"Unrecognized diplotype '{diplotype}' for gene '{gene}'; defaulting to NM (1.0)",
        stacklevel=2,
    )
    return 1.0


# ── Tissue weight (GTEx integration) ──────────────────────────────────────

_FLUX_TISSUE_TO_GTEX: dict[str, str] = {
    "liver": "Liver",
    "lung": "Lung",
    "prostate": "Prostate",
    "bladder": "Bladder",
    "colon": "Colon",
    "breast": "Breast",
    "kidney": "Kidney",
    "esophagus": "Esophagus",
}

_TISSUE_ALIASES: dict[str, str] = {
    "liver": "liver",
    "hepatic": "liver",
    "lung": "lung",
    "pulmonary": "lung",
    "prostate": "prostate",
    "breast": "breast",
    "colon": "colon",
    "colorectal": "colon",
    "kidney": "kidney",
    "renal": "kidney",
    "bladder": "bladder",
    "lymphocyte": "lymphocyte",
    "blood": "lymphocyte",
    "esophagus": "esophagus",
    "esophageal": "esophagus",
    "stomach": "stomach",
    "gastric": "stomach",
    "intestine": "intestine",
    "nasal_mucosa": "nasal_mucosa",
    "brain": "brain",
    "heart": "heart",
    "muscle": "muscle",
    "adipose": "adipose",
    "skin": "skin",
    "placenta": "placenta",
}


def _normalize_tissue(tissue: str) -> str:
    """Normalize a tissue name string to a canonical key."""
    return _TISSUE_ALIASES.get(tissue.lower().strip(), tissue.lower().strip())


def _normalize_tissue_weight_source(
    tissue_weight_source: FluxTissueWeightSource | str,
) -> FluxTissueWeightSource:
    """Normalize tissue-weight source labels to a supported enum."""
    if isinstance(tissue_weight_source, FluxTissueWeightSource):
        return tissue_weight_source

    normalized = str(tissue_weight_source).strip().lower()
    if normalized == FluxTissueWeightSource.CURATED.value:
        return FluxTissueWeightSource.CURATED
    if normalized == FluxTissueWeightSource.GTEX.value:
        return FluxTissueWeightSource.GTEX
    raise ValueError(
        f"Unknown tissue_weight_source '{tissue_weight_source}'. "
        "Expected 'curated' or 'gtex'."
    )


def get_flux_tissue_weight(
    gene: str,
    tissue: str,
    tissue_weight_source: FluxTissueWeightSource | str = FluxTissueWeightSource.CURATED,
) -> float:
    """Return tissue expression weight for an enzyme in a given tissue.

    The default ``curated`` mode preserves the original ``04_flux_model``
    scientific calibration, which was developed and validated against the
    curated weights stored in ``kinetic_parameters.json``. The optional
    ``gtex`` mode uses quantitative GTEx weights where available, and falls
    back to the curated table for non-GTEx tissues or genes missing from GTEx.

    Args:
        gene: Gene/enzyme symbol (e.g. "CYP1A1").
        tissue: Tissue name (e.g. "Lung", "liver").
        tissue_weight_source: ``"curated"`` (default) or ``"gtex"``.

    Returns:
        Expression weight between 0.0 and 1.0.  Returns 0.5 if the gene
        is not found in any source (moderate default).
    """
    source = _normalize_tissue_weight_source(tissue_weight_source)
    tissue_key = _normalize_tissue(tissue)

    # Explicit GTEx mode: use quantitative GTEx data when available.
    if source == FluxTissueWeightSource.GTEX:
        gtex_name = _FLUX_TISSUE_TO_GTEX.get(tissue_key)
        if gtex_name is not None:
            try:
                from .tissue_subgraphs import get_tissue_weights

                weights = get_tissue_weights(gtex_name)
                if gene in weights:
                    return weights[gene]
            except (ImportError, FileNotFoundError, ValueError):
                pass

    # Curated source model, used by the original standalone flux extension.
    params = _load_kinetic_params()
    tw = params["tissue_expression_weights"]

    if gene in tw:
        gene_weights = tw[gene]
        if tissue_key in gene_weights:
            return gene_weights[tissue_key]
        # Partial match
        for k, v in gene_weights.items():
            if tissue_key in k or k in tissue_key:
                return v
        # Gene exists but tissue not listed
        return 0.2
    else:
        # Gene not in table — moderate default
        return 0.5


def tissue_weight(
    gene: str,
    tissue: str,
    tissue_weight_source: FluxTissueWeightSource | str = FluxTissueWeightSource.CURATED,
) -> float:
    """Source-compatible alias for :func:`get_flux_tissue_weight`."""
    return get_flux_tissue_weight(gene, tissue, tissue_weight_source=tissue_weight_source)


# ── Risk classification ────────────────────────────────────────────────────


def classify_risk(net_ratio: float) -> RiskClassification:
    """Classify an activation/detoxification net ratio into a risk tier.

    Thresholds:
        <0.5 PROTECTIVE, <1.0 LOW, <2.0 MODERATE, <5.0 ELEVATED, >=5.0 HIGH
    """
    if net_ratio < 0.5:
        return RiskClassification.PROTECTIVE
    elif net_ratio < 1.0:
        return RiskClassification.LOW
    elif net_ratio < 2.0:
        return RiskClassification.MODERATE
    elif net_ratio < 5.0:
        return RiskClassification.ELEVATED
    else:
        return RiskClassification.HIGH


def _classify_risk(net_ratio: float) -> str:
    """Source-compatible string wrapper around :func:`classify_risk`."""
    return classify_risk(net_ratio).value


# ── Helper ─────────────────────────────────────────────────────────────────


def _get_default_concentration(carcinogen_class: str) -> float:
    """Return default environmental exposure concentration in uM."""
    params = _load_kinetic_params()
    defaults = params["metadata"]["exposure_defaults_uM"]
    class_map = {
        "PAH": defaults["BaP"],
        "Aflatoxin": defaults["AFB1"],
        "Aldehyde": defaults["acetaldehyde"],
        "Nitrosamine": defaults["NNK"],
        "NDMA": defaults["NDMA"],
        "HCA": defaults["PhIP"],
        "Benzene": defaults["benzene"],
    }
    return class_map.get(carcinogen_class, 0.1)


# ── Pathway-specific flux calculators ──────────────────────────────────────


def _compute_pah_flux(
    genotypes: dict,
    tissue: str,
    S: float,
    tissue_weight_source: FluxTissueWeightSource,
) -> dict:
    """Compute PAH (BaP) activation and detoxification fluxes."""
    params = _load_kinetic_params()
    p = params["carcinogen_classes"]["PAH"]["pathways"]
    activation_enzymes: dict[str, Any] = {}
    detox_enzymes: dict[str, Any] = {}

    # --- ACTIVATION ---
    # CYP1A1
    cyp1a1_p = p["activation"]["CYP1A1"]
    gm = genotype_modifier(genotypes.get("CYP1A1", "NM"), "CYP1A1")
    tw = get_flux_tissue_weight("CYP1A1", tissue, tissue_weight_source)
    v_cyp1a1 = michaelis_menten(
        S, cyp1a1_p["Vmax_pmol_min_pmolP450"] * gm * tw, cyp1a1_p["Km_uM"]
    )
    activation_enzymes["CYP1A1"] = {
        "flux": round(v_cyp1a1, 4),
        "genotype_modifier": gm,
        "tissue_weight": tw,
        "confidence": cyp1a1_p["confidence"],
    }

    # CYP1B1
    cyp1b1_p = p["activation"]["CYP1B1"]
    gm1b1 = genotype_modifier(genotypes.get("CYP1B1", "NM"), "CYP1B1")
    tw1b1 = get_flux_tissue_weight("CYP1B1", tissue, tissue_weight_source)
    v_cyp1b1 = michaelis_menten(
        S, cyp1b1_p["Vmax_pmol_min_pmolP450"] * gm1b1 * tw1b1, cyp1b1_p["Km_uM"]
    )
    activation_enzymes["CYP1B1"] = {
        "flux": round(v_cyp1b1, 4),
        "genotype_modifier": gm1b1,
        "tissue_weight": tw1b1,
        "confidence": cyp1b1_p["confidence"],
    }

    # EPHX1 (intermediate efficiency factor)
    ephx1_p = p["activation"]["EPHX1"]
    ephx1_gm = genotype_modifier(genotypes.get("EPHX1", "NM"), "EPHX1")
    ephx1_tw = get_flux_tissue_weight("EPHX1", tissue, tissue_weight_source)
    ephx1_efficiency = min(
        1.0, (ephx1_p["CLint"] / 40.0) * ephx1_gm * ephx1_tw
    )

    total_activation_raw = v_cyp1a1 + v_cyp1b1
    total_activation = total_activation_raw * ephx1_efficiency

    # --- DETOXIFICATION ---
    # GSTM1
    gstm1_p = p["detoxification"]["GSTM1"]
    gstm1_gm = genotype_modifier(genotypes.get("GSTM1", "NM"), "GSTM1")
    gstm1_tw = get_flux_tissue_weight("GSTM1", tissue, tissue_weight_source)
    v_gstm1 = gstm1_p["kcat_s"] * gstm1_gm * gstm1_tw * S / (gstm1_p["Km_uM"] + S)
    detox_enzymes["GSTM1"] = {
        "flux": round(v_gstm1, 6),
        "genotype_modifier": gstm1_gm,
        "tissue_weight": gstm1_tw,
        "confidence": gstm1_p["confidence"],
    }

    # GSTP1
    gstp1_p = p["detoxification"]["GSTP1"]
    gstp1_gm = genotype_modifier(genotypes.get("GSTP1", "NM"), "GSTP1")
    gstp1_tw = get_flux_tissue_weight("GSTP1", tissue, tissue_weight_source)
    v_gstp1 = gstp1_p["kcat_s"] * gstp1_gm * gstp1_tw * S / (gstp1_p["Km_uM"] + S)
    detox_enzymes["GSTP1"] = {
        "flux": round(v_gstp1, 6),
        "genotype_modifier": gstp1_gm,
        "tissue_weight": gstp1_tw,
        "confidence": gstp1_p["confidence"],
    }

    total_detox_raw = v_gstm1 + v_gstp1
    # CLint normalization: CYP1A1 CLint 1100 / (GSTM1 CLint 0.024 * 60) = 764
    GST_SCALE = 764.0
    total_detox = total_detox_raw * GST_SCALE

    return {
        "activation_enzymes": activation_enzymes,
        "detox_enzymes": detox_enzymes,
        "total_activation": round(total_activation, 4),
        "total_detox": round(total_detox, 4),
        "ephx1_efficiency": round(ephx1_efficiency, 3),
        "unit_note": "Activation in pmol/min/pmolP450; detox scaled via CLint normalization",
    }


def _compute_aflatoxin_flux(
    genotypes: dict,
    tissue: str,
    S: float,
    tissue_weight_source: FluxTissueWeightSource,
) -> dict:
    """Compute AFB1 activation and detoxification fluxes."""
    params = _load_kinetic_params()
    p = params["carcinogen_classes"]["Aflatoxin"]["pathways"]
    activation_enzymes: dict[str, Any] = {}
    detox_enzymes: dict[str, Any] = {}

    # CYP3A4 — Hill kinetics
    cyp3a4_p = p["activation"]["CYP3A4"]
    gm3a4 = genotype_modifier(genotypes.get("CYP3A4", "NM"), "CYP3A4")
    tw3a4 = get_flux_tissue_weight("CYP3A4", tissue, tissue_weight_source)
    v_cyp3a4 = hill_equation(
        S,
        cyp3a4_p["Vmax_pmol_min_pmolP450"] * gm3a4 * tw3a4,
        cyp3a4_p["Km_uM"],
        cyp3a4_p["hill_n"],
    )
    activation_enzymes["CYP3A4"] = {
        "flux": round(v_cyp3a4, 4),
        "kinetics": "hill",
        "n": cyp3a4_p["hill_n"],
        "genotype_modifier": gm3a4,
        "tissue_weight": tw3a4,
        "confidence": cyp3a4_p["confidence"],
        "fraction_contribution": 0.45,
    }

    # CYP1A2 — Michaelis-Menten
    cyp1a2_p = p["activation"]["CYP1A2"]
    gm1a2 = genotype_modifier(genotypes.get("CYP1A2", "NM"), "CYP1A2")
    tw1a2 = get_flux_tissue_weight("CYP1A2", tissue, tissue_weight_source)
    v_cyp1a2 = michaelis_menten(
        S,
        cyp1a2_p["Vmax_pmol_min_pmolP450"] * gm1a2 * tw1a2,
        cyp1a2_p["Km_uM"],
    )
    activation_enzymes["CYP1A2"] = {
        "flux": round(v_cyp1a2, 4),
        "kinetics": "michaelis_menten",
        "genotype_modifier": gm1a2,
        "tissue_weight": tw1a2,
        "confidence": cyp1a2_p["confidence"],
        "fraction_contribution": 0.49,
    }

    total_activation = v_cyp3a4 + v_cyp1a2

    # CYP3A4 AFQ1 (detox)
    afq1_p = p["detoxification"]["CYP3A4_AFQ1"]
    v_afq1 = hill_equation(
        S,
        afq1_p["Vmax_pmol_min_pmolP450"] * gm3a4 * tw3a4,
        afq1_p["Km_uM"],
        n=2.0,
    )
    detox_enzymes["CYP3A4_AFQ1"] = {
        "flux": round(v_afq1, 4),
        "genotype_modifier": gm3a4,
        "tissue_weight": tw3a4,
        "confidence": afq1_p["confidence"],
    }

    # GSTA1 (estimated)
    gsta1_gm = genotype_modifier(genotypes.get("GSTA1", "NM"), "GSTA1")
    gsta1_tw = get_flux_tissue_weight("GSTM1", tissue, tissue_weight_source)  # proxy
    GSTA1_VMAX_EST = 0.05
    GSTA1_KM_EST = 10.0
    v_gsta1 = michaelis_menten(S, GSTA1_VMAX_EST * gsta1_gm * gsta1_tw, GSTA1_KM_EST)
    detox_enzymes["GSTA1_conjugation"] = {
        "flux": round(v_gsta1, 6),
        "genotype_modifier": gsta1_gm,
        "tissue_weight": gsta1_tw,
        "confidence": "low",
    }

    total_detox = v_afq1 + v_gsta1

    return {
        "activation_enzymes": activation_enzymes,
        "detox_enzymes": detox_enzymes,
        "total_activation": round(total_activation, 4),
        "total_detox": round(total_detox, 6),
        "unit_note": "All fluxes in pmol/min/pmolP450; GSTA1 Vmax is estimated",
    }


def _compute_aldehyde_flux(
    genotypes: dict,
    tissue: str,
    S: float,
    tissue_weight_source: FluxTissueWeightSource,
) -> dict:
    """Compute aldehyde (acetaldehyde) clearance flux."""
    params = _load_kinetic_params()
    p = params["carcinogen_classes"]["Aldehyde"]["pathways"]["acetaldehyde_clearance"]
    detox_enzymes: dict[str, Any] = {}

    # Determine ALDH2 genotype
    aldh2_gt = genotypes.get("ALDH2", "*1/*1")
    if aldh2_gt in ("*1/*1", "NM", "WT", "wildtype"):
        aldh2_p = p["ALDH2_star1"]
        aldh2_gm = 1.0
        aldh2_km = aldh2_p["Km_uM"]
        aldh2_vmax = aldh2_p["Vmax_U_per_mg"]
    elif aldh2_gt in ("*1/*2", "heterozygote"):
        aldh2_p = p["ALDH2_star1"]
        aldh2_gm = genotype_modifier("*1/*2", "ALDH2")  # 0.25
        aldh2_km = aldh2_p["Km_uM"]
        aldh2_vmax = aldh2_p["Vmax_U_per_mg"]
    elif aldh2_gt in ("*2/*2", "PM", "PM_ALDH2"):
        aldh2_p = p["ALDH2_star2_homozygous"]
        aldh2_gm = 1.0  # parameters already reflect variant
        aldh2_km = aldh2_p["Km_uM"]
        aldh2_vmax = aldh2_p["Vmax_U_per_mg"]
    else:
        aldh2_p = p["ALDH2_star1"]
        aldh2_gm = genotype_modifier(aldh2_gt, "ALDH2")
        aldh2_km = aldh2_p["Km_uM"]
        aldh2_vmax = aldh2_p["Vmax_U_per_mg"]

    tw_aldh2 = get_flux_tissue_weight("ALDH2", tissue, tissue_weight_source)
    v_aldh2 = michaelis_menten(S, aldh2_vmax * aldh2_gm * tw_aldh2, aldh2_km)
    detox_enzymes["ALDH2"] = {
        "flux": round(v_aldh2, 6),
        "genotype": aldh2_gt,
        "genotype_modifier": aldh2_gm,
        "tissue_weight": tw_aldh2,
        "CLint": round((aldh2_vmax * aldh2_gm * tw_aldh2) / aldh2_km, 4),
        "confidence": "high",
    }

    # ALDH1A1 (backup)
    aldh1a1_p = p["ALDH1A1"]
    aldh1a1_gm = genotype_modifier(genotypes.get("ALDH1A1", "NM"), "ALDH1A1")
    tw_aldh1a1 = get_flux_tissue_weight("ALDH1A1", tissue, tissue_weight_source)
    v_aldh1a1 = michaelis_menten(
        S, aldh1a1_p["Vmax_U_per_mg"] * aldh1a1_gm * tw_aldh1a1, aldh1a1_p["Km_uM"]
    )
    detox_enzymes["ALDH1A1"] = {
        "flux": round(v_aldh1a1, 6),
        "genotype_modifier": aldh1a1_gm,
        "tissue_weight": tw_aldh1a1,
        "confidence": "high",
    }

    total_detox = v_aldh2 + v_aldh1a1

    # Ethanol -> Acetaldehyde production
    adh_p = params["carcinogen_classes"]["Aldehyde"]["pathways"]["ethanol_oxidation"]
    adh_gt = genotypes.get("ADH1B", "*1/*1")
    if adh_gt in ("*2/*2", "fast", "RM"):
        adh_params = adh_p["ADH1B_star2"]
    else:
        adh_params = adh_p["ADH1B_star1"]

    eth_conc = params["metadata"]["exposure_defaults_uM"]["ethanol"]
    v_adh = michaelis_menten(
        eth_conc, adh_params["Vmax_U_per_mg"], adh_params["Km_uM"]
    )

    return {
        "activation_enzymes": {
            "ADH1B": {
                "reaction": "Ethanol -> Acetaldehyde",
                "flux": round(v_adh, 6),
                "genotype": adh_gt,
                "genotype_modifier": 1.0,
                "tissue_weight": 1.0,
                "confidence": "high",
            }
        },
        "detox_enzymes": detox_enzymes,
        "total_activation": round(v_adh, 6),
        "total_detox": round(total_detox, 6),
        "unit_note": "Flux in U/mg; ratio dimensionally consistent",
    }


def _compute_nitrosamine_flux(
    genotypes: dict,
    tissue: str,
    S: float,
    tissue_weight_source: FluxTissueWeightSource,
) -> dict:
    """Compute NNK activation flux."""
    params = _load_kinetic_params()
    p = params["carcinogen_classes"]["Nitrosamine"]["pathways"]
    activation_enzymes: dict[str, Any] = {}

    # CYP2A13
    cyp2a13_p = p["activation"]["CYP2A13"]
    gm2a13 = genotype_modifier(genotypes.get("CYP2A13", "NM"), "CYP2A13")
    tw2a13 = get_flux_tissue_weight("CYP2A13", tissue, tissue_weight_source)
    v_cyp2a13 = michaelis_menten(
        S,
        cyp2a13_p["Vmax_pmol_min_pmolP450"] * gm2a13 * tw2a13,
        cyp2a13_p["Km_uM"],
    )
    activation_enzymes["CYP2A13"] = {
        "flux": round(v_cyp2a13, 6),
        "genotype_modifier": gm2a13,
        "tissue_weight": tw2a13,
        "confidence": cyp2a13_p["confidence"],
    }

    # CYP2A6 (~200-fold lower CLint)
    gm2a6 = genotype_modifier(genotypes.get("CYP2A6", "NM"), "CYP2A6")
    tw2a6 = get_flux_tissue_weight("CYP2A6", tissue, tissue_weight_source)
    divisor = gm2a13 * tw2a13 + 1e-9
    v_cyp2a6 = v_cyp2a13 * 0.005 * gm2a6 * tw2a6 / divisor
    activation_enzymes["CYP2A6"] = {
        "flux": round(v_cyp2a6, 6),
        "genotype_modifier": gm2a6,
        "tissue_weight": tw2a6,
        "confidence": "moderate",
    }

    total_activation = v_cyp2a13 + v_cyp2a6

    return {
        "activation_enzymes": activation_enzymes,
        "detox_enzymes": {
            "NNAL_reduction": {
                "flux": total_activation * 0.3,
                "genotype_modifier": 1.0,
                "tissue_weight": 1.0,
                "confidence": "estimated",
            }
        },
        "total_activation": round(total_activation, 6),
        "total_detox": round(total_activation * 0.3, 6),
        "unit_note": "Flux in pmol/min/pmolP450",
    }


def _compute_ndma_flux(
    genotypes: dict,
    tissue: str,
    S: float,
    tissue_weight_source: FluxTissueWeightSource,
) -> dict:
    """Compute NDMA activation flux via CYP2E1."""
    params = _load_kinetic_params()
    p = params["carcinogen_classes"]["NDMA"]["pathways"]["activation"]["CYP2E1"]
    gm2e1 = genotype_modifier(genotypes.get("CYP2E1", "NM"), "CYP2E1")
    tw2e1 = get_flux_tissue_weight("CYP2E1", tissue, tissue_weight_source)
    v_cyp2e1 = michaelis_menten(
        S, p["Vmax_pmol_min_mg"] * gm2e1 * tw2e1, p["Km_uM"]
    )

    return {
        "activation_enzymes": {
            "CYP2E1": {
                "flux": round(v_cyp2e1, 4),
                "genotype_modifier": gm2e1,
                "tissue_weight": tw2e1,
                "confidence": p["confidence"],
            }
        },
        "detox_enzymes": {},
        "total_activation": round(v_cyp2e1, 4),
        "total_detox": v_cyp2e1 * 0.1,
        "unit_note": "Flux in pmol/min/mg microsomal protein",
    }


def _compute_hca_flux(
    genotypes: dict,
    tissue: str,
    S: float,
    tissue_weight_source: FluxTissueWeightSource,
) -> dict:
    """Compute PhIP (HCA) activation and detoxification fluxes."""
    params = _load_kinetic_params()
    p = params["carcinogen_classes"]["HCA"]["pathways"]
    activation_enzymes: dict[str, Any] = {}

    # CYP1A2
    cyp1a2_p = p["activation"]["CYP1A2"]
    gm1a2 = genotype_modifier(genotypes.get("CYP1A2", "NM"), "CYP1A2")
    tw1a2 = get_flux_tissue_weight("CYP1A2", tissue, tissue_weight_source)
    v_1a2 = michaelis_menten(
        S,
        cyp1a2_p["Vmax_nmol_min_nmolP450"] * gm1a2 * tw1a2,
        cyp1a2_p["Km_uM"],
    )
    activation_enzymes["CYP1A2"] = {
        "flux": round(v_1a2, 6),
        "genotype_modifier": gm1a2,
        "tissue_weight": tw1a2,
        "confidence": cyp1a2_p["confidence"],
    }

    # CYP1A1
    cyp1a1_p = p["activation"]["CYP1A1"]
    gm1a1 = genotype_modifier(genotypes.get("CYP1A1", "NM"), "CYP1A1")
    tw1a1 = get_flux_tissue_weight("CYP1A1", tissue, tissue_weight_source)
    v_1a1 = michaelis_menten(
        S,
        cyp1a1_p["Vmax_nmol_min_nmolP450"] * gm1a1 * tw1a1,
        cyp1a1_p["Km_uM"],
    )
    activation_enzymes["CYP1A1"] = {
        "flux": round(v_1a1, 6),
        "genotype_modifier": gm1a1,
        "tissue_weight": tw1a1,
        "confidence": cyp1a1_p["confidence"],
    }

    # CYP1B1
    cyp1b1_p = p["activation"]["CYP1B1"]
    gm1b1 = genotype_modifier(genotypes.get("CYP1B1", "NM"), "CYP1B1")
    tw1b1 = get_flux_tissue_weight("CYP1B1", tissue, tissue_weight_source)
    v_1b1 = michaelis_menten(
        S,
        cyp1b1_p["Vmax_nmol_min_nmolP450"] * gm1b1 * tw1b1,
        cyp1b1_p["Km_uM"],
    )
    activation_enzymes["CYP1B1"] = {
        "flux": round(v_1b1, 6),
        "genotype_modifier": gm1b1,
        "tissue_weight": tw1b1,
        "confidence": cyp1b1_p["confidence"],
    }

    total_activation = v_1a2 + v_1a1 + v_1b1

    return {
        "activation_enzymes": activation_enzymes,
        "detox_enzymes": {
            "NAT2_acetylation": {
                "flux": total_activation * 0.2,
                "genotype_modifier": 1.0,
                "tissue_weight": 1.0,
                "confidence": "estimated",
            }
        },
        "total_activation": round(total_activation, 6),
        "total_detox": round(total_activation * 0.2, 6),
        "unit_note": "Flux in nmol/min/nmolP450",
    }


def _compute_benzene_flux(
    genotypes: dict,
    tissue: str,
    S: float,
    tissue_weight_source: FluxTissueWeightSource,
) -> dict:
    """Compute benzene activation flux via CYP2E1."""
    params = _load_kinetic_params()
    p = params["carcinogen_classes"]["Benzene"]["pathways"]["activation"]["CYP2E1_liver"]
    gm2e1 = genotype_modifier(genotypes.get("CYP2E1", "NM"), "CYP2E1")
    tw2e1 = get_flux_tissue_weight("CYP2E1", tissue, tissue_weight_source)
    km = p["Km_uM"]
    vmax_estimate = 100.0
    v_cyp2e1 = michaelis_menten(S, vmax_estimate * gm2e1 * tw2e1, km)

    # NQO1 detox (benzoquinone reduction)
    nqo1_gm = genotype_modifier(genotypes.get("NQO1", "NM"), "NQO1")
    v_nqo1 = v_cyp2e1 * 0.4 * nqo1_gm

    return {
        "activation_enzymes": {
            "CYP2E1": {
                "flux": round(v_cyp2e1, 4),
                "genotype_modifier": gm2e1,
                "tissue_weight": tw2e1,
                "confidence": "moderate",
            }
        },
        "detox_enzymes": {
            "NQO1": {
                "flux": round(v_nqo1, 4),
                "genotype_modifier": nqo1_gm,
                "tissue_weight": 1.0,
                "confidence": "low",
            }
        },
        "total_activation": round(v_cyp2e1, 4),
        "total_detox": round(v_nqo1, 4),
        "unit_note": "Flux in pmol/min/mg (estimated Vmax)",
    }


# ── Helpers for dataclass conversion ───────────────────────────────────────


def _enzyme_flux_from_dict(name: str, d: dict) -> EnzymeFlux:
    """Convert an internal enzyme dict to an EnzymeFlux dataclass."""
    return EnzymeFlux(
        enzyme=name,
        flux=d.get("flux", 0.0),
        genotype_modifier=d.get("genotype_modifier", 1.0),
        tissue_weight=d.get("tissue_weight", 1.0),
        confidence=d.get("confidence", "unknown"),
        fraction=d.get("fraction", 0.0),
        kinetics=d.get("kinetics", "michaelis_menten"),
        note=d.get("note", ""),
    )


# ── Public API ─────────────────────────────────────────────────────────────

_DISPATCH: dict[str, Any] = {
    "PAH": _compute_pah_flux,
    "Aflatoxin": _compute_aflatoxin_flux,
    "Aldehyde": _compute_aldehyde_flux,
    "Nitrosamine": _compute_nitrosamine_flux,
    "NDMA": _compute_ndma_flux,
    "HCA": _compute_hca_flux,
    "Benzene": _compute_benzene_flux,
}


def compute_pathway_flux(
    carcinogen_class: CarcinogenClass | str,
    genotypes: dict[str, str],
    tissue: str,
    substrate_conc_uM: float | None = None,
    tissue_weight_source: FluxTissueWeightSource | str = FluxTissueWeightSource.CURATED,
) -> PathwayFluxResult:
    """Compute activation/detoxification flux for a carcinogen class.

    Args:
        carcinogen_class: Carcinogen class enum or string.
        genotypes: Gene-to-phenotype mapping (e.g. ``{"CYP1A1": "NM"}``).
        tissue: Tissue name (e.g. "Lung", "Liver").
        substrate_conc_uM: Substrate concentration; defaults to
            environmental exposure default.
        tissue_weight_source: ``"curated"`` (source-parity default) or
            ``"gtex"`` for quantitative GTEx weighting.

    Returns:
        :class:`PathwayFluxResult` with activation, detoxification,
        net ratio and risk classification.
    """
    cls_str = carcinogen_class.value if isinstance(carcinogen_class, CarcinogenClass) else carcinogen_class
    weight_source = _normalize_tissue_weight_source(tissue_weight_source)

    if cls_str not in _DISPATCH:
        return PathwayFluxResult(
            carcinogen_class=cls_str,
            tissue=tissue,
            substrate_concentration_uM=0.0,
            genotypes_used=genotypes,
            activation_enzymes=[],
            detox_enzymes=[],
            total_activation=0.0,
            total_detox=0.0,
            net_ratio=0.0,
            risk_classification=RiskClassification.INSUFFICIENT_DATA,
            tissue_weight_source=weight_source,
            warnings=[f"No quantitative model for '{cls_str}'"],
        )

    if substrate_conc_uM is None:
        substrate_conc_uM = _get_default_concentration(cls_str)

    result = _DISPATCH[cls_str](genotypes, tissue, substrate_conc_uM, weight_source)

    act = result["total_activation"]
    det = result["total_detox"]

    if det > 0:
        net_ratio = act / det
    elif act > 0:
        net_ratio = 999.0
    else:
        net_ratio = 1.0

    # Fractional contributions
    for edata in result.get("activation_enzymes", {}).values():
        if isinstance(edata, dict) and "flux" in edata and act > 0:
            edata["fraction"] = round(edata["flux"] / act, 4)
    for edata in result.get("detox_enzymes", {}).values():
        if isinstance(edata, dict) and "flux" in edata and det > 0:
            edata["fraction"] = round(edata["flux"] / det, 4)

    risk = classify_risk(net_ratio)

    # Convert to dataclasses
    act_enzymes = [
        _enzyme_flux_from_dict(name, data)
        for name, data in result.get("activation_enzymes", {}).items()
        if isinstance(data, dict)
    ]
    det_enzymes = [
        _enzyme_flux_from_dict(name, data)
        for name, data in result.get("detox_enzymes", {}).items()
        if isinstance(data, dict)
    ]

    # Warnings
    warn_list: list[str] = []
    all_enzymes = {
        **result.get("activation_enzymes", {}),
        **result.get("detox_enzymes", {}),
    }
    if any(
        isinstance(v, dict) and v.get("confidence") in ("estimated", "low")
        for v in all_enzymes.values()
    ):
        warn_list.append("ESTIMATED_PARAMS")

    return PathwayFluxResult(
        carcinogen_class=cls_str,
        tissue=tissue,
        substrate_concentration_uM=substrate_conc_uM,
        genotypes_used=genotypes,
        activation_enzymes=act_enzymes,
        detox_enzymes=det_enzymes,
        total_activation=round(act, 6),
        total_detox=round(det, 6),
        net_ratio=round(net_ratio, 4),
        risk_classification=risk,
        tissue_weight_source=weight_source,
        unit_note=result.get("unit_note", ""),
        warnings=warn_list,
    )


def compute_full_profile(
    genotypes: dict[str, str],
    tissue: str,
    exposure_profile: dict[str, float] | None = None,
    tissue_weight_source: FluxTissueWeightSource | str = FluxTissueWeightSource.CURATED,
) -> FullProfileResult:
    """Compute flux across all supported carcinogen classes.

    Args:
        genotypes: Gene-to-phenotype mapping.
        tissue: Tissue name.
        exposure_profile: Optional overrides ``{class: concentration_uM}``.
        tissue_weight_source: ``"curated"`` (default) or ``"gtex"``.

    Returns:
        :class:`FullProfileResult` with per-class results and summary.
    """
    classes = ["PAH", "Aflatoxin", "Aldehyde", "Nitrosamine", "NDMA", "HCA", "Benzene"]
    exposure_profile = exposure_profile or {}
    weight_source = _normalize_tissue_weight_source(tissue_weight_source)

    results: dict[str, PathwayFluxResult] = {}
    for cls in classes:
        conc = exposure_profile.get(cls)
        results[cls] = compute_pathway_flux(
            cls,
            genotypes,
            tissue,
            conc,
            tissue_weight_source=weight_source,
        )

    elevated = [
        c
        for c, r in results.items()
        if r.risk_classification in (RiskClassification.ELEVATED, RiskClassification.HIGH)
    ]
    moderate = [
        c for c, r in results.items() if r.risk_classification == RiskClassification.MODERATE
    ]

    return FullProfileResult(
        tissue=tissue,
        genotypes=genotypes,
        per_class_results=results,
        elevated_or_high_risk_classes=elevated,
        moderate_risk_classes=moderate,
        total_classes_modeled=len(classes),
        tissue_weight_source=weight_source,
    )


def sensitivity_analysis(
    carcinogen_class: CarcinogenClass | str,
    gene: str,
    tissue: str,
    substrate_conc_uM: float | None = None,
    tissue_weight_source: FluxTissueWeightSource | str = FluxTissueWeightSource.CURATED,
) -> SensitivityResult:
    """Assess how changing one gene's genotype shifts the net ratio.

    Tests PM, IM, NM, RM, UM (or null for GSTM1/GSTT1, or star alleles
    for ALDH2) while holding all other genes at NM.

    Args:
        carcinogen_class: Carcinogen class.
        gene: Gene to vary.
        tissue: Tissue name.
        substrate_conc_uM: Optional substrate concentration.
        tissue_weight_source: ``"curated"`` (default) or ``"gtex"``.

    Returns:
        :class:`SensitivityResult` with per-phenotype ratios.
    """
    cls_str = carcinogen_class.value if isinstance(carcinogen_class, CarcinogenClass) else carcinogen_class
    weight_source = _normalize_tissue_weight_source(tissue_weight_source)

    base_genotypes = {
        g: "NM"
        for g in [
            "CYP1A1", "CYP1B1", "CYP1A2", "CYP3A4", "CYP3A5",
            "CYP2A13", "CYP2A6", "CYP2E1", "EPHX1",
            "GSTM1", "GSTP1", "ALDH2", "ALDH1A1", "ADH1B",
            "NQO1", "CYP2D6", "CYP2B6",
        ]
    }

    test_phenotypes = ["PM", "IM", "NM", "RM", "UM"]
    if gene in ("GSTM1", "GSTT1"):
        test_phenotypes = ["null", "NM", "RM"]
    elif gene == "ALDH2":
        test_phenotypes = ["*1/*1", "*1/*2", "*2/*2"]

    baseline = compute_pathway_flux(
        cls_str,
        base_genotypes,
        tissue,
        substrate_conc_uM,
        tissue_weight_source=weight_source,
    )
    baseline_ratio = baseline.net_ratio

    sensitivity_results: dict[str, dict[str, Any]] = {}
    for pt in test_phenotypes:
        gt = dict(base_genotypes)
        gt[gene] = pt
        r = compute_pathway_flux(
            cls_str,
            gt,
            tissue,
            substrate_conc_uM,
            tissue_weight_source=weight_source,
        )
        net = r.net_ratio

        if isinstance(baseline_ratio, (int, float)) and baseline_ratio > 0:
            delta = round(net - baseline_ratio, 4)
            fold_change = round(net / baseline_ratio, 4)
        else:
            delta = None
            fold_change = None

        sensitivity_results[pt] = {
            "net_ratio": net,
            "risk_classification": r.risk_classification.value,
            "delta_from_NM_baseline": delta,
            "fold_change_from_NM": fold_change,
        }

    max_fc = max(
        (
            v["fold_change_from_NM"]
            for v in sensitivity_results.values()
            if v["fold_change_from_NM"] is not None
        ),
        default=None,
    )

    return SensitivityResult(
        carcinogen_class=cls_str,
        gene_varied=gene,
        tissue=tissue,
        baseline_ratio=baseline_ratio,
        results_by_phenotype=sensitivity_results,
        max_fold_change=max_fc,
        tissue_weight_source=weight_source,
    )


def run_validation_cases(
    tissue_weight_source: FluxTissueWeightSource | str = FluxTissueWeightSource.CURATED,
) -> None:
    """Run built-in validation cases and print a human-readable summary."""
    weight_source = _normalize_tissue_weight_source(tissue_weight_source)
    print("=" * 72)
    print("MetalloGraph Flux Engine — Validation Cases")
    print(f"Tissue weights: {weight_source.value}")
    print("=" * 72)

    baseline_pah = compute_pathway_flux(
        "PAH",
        {"CYP1A1": "NM", "GSTM1": "NM", "CYP1B1": "NM", "GSTP1": "NM", "EPHX1": "NM"},
        "Lung",
        0.1,
        tissue_weight_source=weight_source,
    )
    gstm1_null = compute_pathway_flux(
        "PAH",
        {"CYP1A1": "NM", "GSTM1": "null", "CYP1B1": "NM", "GSTP1": "NM", "EPHX1": "NM"},
        "Lung",
        0.1,
        tissue_weight_source=weight_source,
    )
    print("\n[CASE 1] PAH in Lung: CYP1A1 NM + GSTM1 null")
    print(f"  Baseline net ratio : {baseline_pah.net_ratio}")
    print(f"  GSTM1-null ratio   : {gstm1_null.net_ratio}")
    print(f"  Risk classification: {gstm1_null.risk_classification.value}")

    aldh2_wt = compute_pathway_flux(
        "Aldehyde",
        {"ALDH2": "*1/*1", "ALDH1A1": "NM", "ADH1B": "*1/*1"},
        "Liver",
        10.0,
        tissue_weight_source=weight_source,
    )
    aldh2_het = compute_pathway_flux(
        "Aldehyde",
        {"ALDH2": "*1/*2", "ALDH1A1": "NM", "ADH1B": "*1/*1"},
        "Liver",
        10.0,
        tissue_weight_source=weight_source,
    )
    print("\n[CASE 2] Aldehyde clearance: ALDH2 *1/*2 heterozygote")
    print(f"  Wildtype detox flux : {aldh2_wt.total_detox:.6f}")
    print(f"  Heterozygote detox  : {aldh2_het.total_detox:.6f}")
    print(f"  Risk classification : {aldh2_het.risk_classification.value}")

    um_null = compute_pathway_flux(
        "PAH",
        {"CYP1A1": "UM", "GSTM1": "null", "CYP1B1": "NM", "GSTP1": "NM", "EPHX1": "NM"},
        "Lung",
        0.1,
        tissue_weight_source=weight_source,
    )
    print("\n[CASE 3] PAH in Lung: CYP1A1 UM + GSTM1 null")
    print(f"  Net ratio           : {um_null.net_ratio}")
    print(f"  Risk classification : {um_null.risk_classification.value}")

    print("\n" + "=" * 72)
    print("Validation complete.")
    print("=" * 72)


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint compatible with the original standalone flux module."""
    parser = argparse.ArgumentParser(
        description="MetalloGraph metabolic flux engine",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python -m MetalloGraph.flux_engine --genotypes '{"CYP1A1":"NM","GSTM1":"null"}' --tissue Lung --carcinogen PAH
  python -m MetalloGraph.flux_engine --full-profile --genotypes '{"ALDH2":"*1/*2"}' --tissue Liver
  python -m MetalloGraph.flux_engine --sensitivity --gene GSTM1 --carcinogen PAH --tissue Lung
  python -m MetalloGraph.flux_engine --validate
        """,
    )
    parser.add_argument("--genotypes", type=str, default="{}", help="JSON string of gene-to-phenotype mappings")
    parser.add_argument("--tissue", type=str, default="Liver", help="Target tissue")
    parser.add_argument("--carcinogen", type=str, default=None, help="Carcinogen class to model")
    parser.add_argument("--concentration", type=float, default=None, help="Substrate concentration in uM")
    parser.add_argument("--full-profile", action="store_true", help="Compute all carcinogen classes")
    parser.add_argument("--validate", action="store_true", help="Run built-in validation cases")
    parser.add_argument("--sensitivity", action="store_true", help="Run sensitivity analysis for one gene")
    parser.add_argument("--gene", type=str, default=None, help="Gene to vary for sensitivity analysis")
    parser.add_argument("--output-json", action="store_true", help="Output JSON")
    parser.add_argument(
        "--tissue-weight-source",
        choices=[FluxTissueWeightSource.CURATED.value, FluxTissueWeightSource.GTEX.value],
        default=FluxTissueWeightSource.CURATED.value,
        help="Use curated source-parity tissue weights (default) or GTEx quantitative weights.",
    )

    args = parser.parse_args(argv)
    weight_source = _normalize_tissue_weight_source(args.tissue_weight_source)

    if args.validate:
        run_validation_cases(weight_source)
        return 0

    try:
        genotypes = json.loads(args.genotypes)
    except json.JSONDecodeError as exc:
        print(f"ERROR: Could not parse --genotypes JSON: {exc}", file=sys.stderr)
        return 1

    if args.sensitivity:
        if not args.gene:
            print("ERROR: --sensitivity requires --gene", file=sys.stderr)
            return 1
        result_obj: Any = sensitivity_analysis(
            args.carcinogen or "PAH",
            args.gene,
            args.tissue,
            args.concentration,
            tissue_weight_source=weight_source,
        )
    elif args.full_profile or not args.carcinogen:
        result_obj = compute_full_profile(
            genotypes,
            args.tissue,
            tissue_weight_source=weight_source,
        )
    else:
        result_obj = compute_pathway_flux(
            args.carcinogen,
            genotypes,
            args.tissue,
            args.concentration,
            tissue_weight_source=weight_source,
        )

    print(json.dumps(asdict(result_obj), indent=2, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
