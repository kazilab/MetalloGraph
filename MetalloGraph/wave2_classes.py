"""Wave 2 carcinogen class expansion: Aldehydes, Dioxins/AhR, Dietary
N-Nitroso compounds, and Chlorinated Solvents.

This module packages the full Wave 2 scientific payload (34 curated source
nodes, 43 edges) and adds one package-native helper node for ``Ethanol`` so the
aldehyde branch resolves cleanly inside MetalloGraph without relying on a
dangling cross-reference.

Classes included:
- Class 11: Aldehydes (Formaldehyde, Acetaldehyde) — IARC Group 1
- Class 12: Dioxins/AhR (TCDD, PCB-126) — IARC Group 1
- Class 13: Dietary N-Nitroso (NDMA, NDEA) — IARC Group 2A
- Class 14: Chlorinated Solvents (TCE, PCE) — IARC Group 1/2A
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .models import Edge, EdgeType, KnowledgeGraph, Node, NodeType, ProvenanceRecord


@dataclass
class CarcinogenClassProfile:
    """Profile for a Wave 2 carcinogen class."""

    class_id: int
    class_name: str
    display_name: str
    carcinogens: list[str]
    key_enzymes: list[str]
    cross_referenced_enzymes: list[str]
    target_organs: list[str]
    pmid_references: list[str] = field(default_factory=list)


# ── Class Profiles ────────────────────────────────────────────────────────

WAVE2_CLASS_PROFILES: dict[str, CarcinogenClassProfile] = {
    "Aldehydes": CarcinogenClassProfile(
        class_id=11,
        class_name="Aldehydes",
        display_name="Aldehydes",
        carcinogens=["Formaldehyde", "Acetaldehyde"],
        key_enzymes=["ALDH2", "ADH1B", "ADH1C", "ADH5", "FANCD2"],
        cross_referenced_enzymes=[],
        target_organs=["nasopharynx", "esophagus", "liver"],
        pmid_references=["PMC7941978", "PMC4376259", "PMC7758861", "PMC5324749"],
    ),
    "Dioxins_AhR": CarcinogenClassProfile(
        class_id=12,
        class_name="Dioxins_AhR",
        display_name="Dioxins / AhR Ligands",
        carcinogens=["TCDD", "PCB_126"],
        key_enzymes=["AHR", "ARNT", "AHRR"],
        cross_referenced_enzymes=["CYP1A1", "CYP1B1"],
        target_organs=["liver", "lung", "soft tissue"],
        pmid_references=["PMC3748760", "srep34989"],
    ),
    "Dietary_NNitroso": CarcinogenClassProfile(
        class_id=13,
        class_name="Dietary_NNitroso",
        display_name="Dietary N-Nitroso Compounds",
        carcinogens=["NDMA", "NDEA"],
        key_enzymes=[],
        cross_referenced_enzymes=["CYP2E1", "CYP2A6", "MGMT"],
        target_organs=["liver", "esophagus", "stomach"],
        pmid_references=["40390554"],
    ),
    "Chlorinated_Solvents": CarcinogenClassProfile(
        class_id=14,
        class_name="Chlorinated_Solvents",
        display_name="Chlorinated Solvents",
        carcinogens=["TCE", "PCE"],
        key_enzymes=["CCBL1"],
        cross_referenced_enzymes=["CYP2E1", "GSTT1"],
        target_organs=["kidney", "liver"],
        pmid_references=["20663906", "PMC3867557"],
    ),
}


# ── Node Data ─────────────────────────────────────────────────────────────

# Cross-referenced node IDs: nodes expected to exist in the core graph.
# The merge function skips these when they already exist.
WAVE2_CROSS_REFERENCES: dict[str, list[str]] = {
    "Aldehydes": [],
    "Dioxins_AhR": ["CYP1A1", "CYP1B1"],
    "Dietary_NNitroso": ["CYP2E1", "CYP2A6", "MGMT"],
    "Chlorinated_Solvents": ["CYP2E1", "GSTT1"],
}


WAVE2_CARCINOGEN_NODES: list[dict[str, Any]] = [
    # Class 11: Aldehydes
    {
        "id": "Formaldehyde",
        "label": "Formaldehyde",
        "type": "Carcinogen",
        "group": "Aldehyde",
        "iarc": "Group 1",
        "detail": "Building materials, industrial use, vehicle exhaust; also produced endogenously via one-carbon metabolism. IARC Group 1 carcinogen for nasopharyngeal cancer.",
        "exposure": "inhalation (occupational, indoor air), endogenous metabolism",
        "class_name": "Aldehydes",
    },
    {
        "id": "Acetaldehyde",
        "label": "Acetaldehyde",
        "type": "Carcinogen",
        "group": "Aldehyde",
        "iarc": "Group 1",
        "detail": "Primary metabolite of ethanol (ADH1B oxidation); also found in tobacco smoke and fruit ripening. IARC Group 1 carcinogen associated with esophageal squamous cell carcinoma.",
        "exposure": "ethanol metabolism, tobacco smoke, fermented foods",
        "class_name": "Aldehydes",
    },
    # Class 12: Dioxins/AhR
    {
        "id": "TCDD",
        "label": "TCDD",
        "type": "Carcinogen",
        "group": "Dioxin",
        "iarc": "Group 1",
        "detail": "2,3,7,8-Tetrachlorodibenzo-para-dioxin; most potent AhR ligand with picomolar binding affinity. Half-life 7-11 years. Acts as tumor promoter via epigenetic reprogramming, not direct genotoxin.",
        "exposure": "industrial byproduct, incineration, contaminated food (bioaccumulation)",
        "class_name": "Dioxins_AhR",
    },
    {
        "id": "PCB_126",
        "label": "PCB 126",
        "type": "Carcinogen",
        "group": "PCB",
        "iarc": "Group 1",
        "detail": "3,3',4,4',5-Pentachlorobiphenyl; dioxin-like PCB with WHO-TEF 0.1 relative to TCDD. Persistent organic pollutant that activates AhR pathway.",
        "exposure": "legacy industrial contamination, fish/seafood bioaccumulation",
        "class_name": "Dioxins_AhR",
    },
    # Class 13: Dietary N-Nitroso
    {
        "id": "NDMA",
        "label": "NDMA (N-nitrosodimethylamine)",
        "type": "Carcinogen",
        "group": "Nitrosamine",
        "iarc": "Group 2A",
        "detail": "N-nitrosodimethylamine; potent hepatocarcinogen activated by CYP2E1 (primary) and CYP2A6 (secondary) via alpha-hydroxylation, yielding methylating intermediates that form O6-methyl-dG adducts.",
        "exposure": "processed meats, cured foods, tobacco smoke, contaminated water, drug impurities",
        "class_name": "Dietary_NNitroso",
    },
    {
        "id": "NDEA",
        "label": "NDEA",
        "type": "Carcinogen",
        "group": "Nitrosamine",
        "iarc": "Group 2A",
        "detail": "N-Nitrosodiethylamine; structurally related to NDMA. Found in cured meats, tobacco, and cosmetics. Activated by CYP2E1 alpha-hydroxylation analogous to NDMA pathway.",
        "exposure": "cured meats, tobacco smoke, cosmetics",
        "class_name": "Dietary_NNitroso",
    },
    # Class 14: Chlorinated Solvents
    {
        "id": "TCE",
        "label": "TCE",
        "type": "Carcinogen",
        "group": "Chlorinated_Solvent",
        "iarc": "Group 1",
        "detail": "Trichloroethylene; Group 1 carcinogen for kidney cancer. Unique inverted bioactivation: GSTT1-mediated GSH conjugation is the bioactivation pathway (not detoxification), generating renal-toxic metabolites via CCBL1.",
        "exposure": "dry cleaning, metal degreasing, Superfund sites, contaminated groundwater",
        "class_name": "Chlorinated_Solvents",
    },
    {
        "id": "PCE",
        "label": "PCE",
        "type": "Carcinogen",
        "group": "Chlorinated_Solvent",
        "iarc": "Group 2A",
        "detail": "Tetrachloroethylene (perchloroethylene); current dry cleaning solvent. CYP2E1 oxidation to trichloroacetic acid. IARC Group 2A probable carcinogen.",
        "exposure": "dry cleaning (occupational/residential), contaminated water",
        "class_name": "Chlorinated_Solvents",
    },
]


# Package-native bridge node: the source Wave 2 export expects ``Ethanol`` to
# exist elsewhere. MetalloGraph does not seed that node in the core graph, so
# add it here to keep the acetaldehyde branch traversable.
WAVE2_AUXILIARY_NODES: list[dict[str, Any]] = [
    {
        "id": "Ethanol",
        "label": "Ethanol",
        "type": "Carcinogen",
        "group": "Alcohol",
        "iarc": "Group 1 (alcoholic beverages)",
        "detail": "Upstream alcohol substrate represented to connect ADH-mediated oxidation to intracellular acetaldehyde formation. Included as a package bridge so the aldehyde pathway resolves in standalone and merged graphs.",
        "exposure": "alcoholic beverages",
        "class_name": "Aldehydes",
    }
]


WAVE2_ENZYME_NODES: list[dict[str, Any]] = [
    # Class 11: Aldehydes
    {
        "id": "ALDH2",
        "label": "ALDH2",
        "type": "Enzyme",
        "phase": "II",
        "role": "Detoxification",
        "detail": "Mitochondrial aldehyde dehydrogenase 2; primary acetaldehyde and formaldehyde clearance. rs671 (ALDH2*2): 6-19x acetaldehyde accumulation.",
        "tissue": "liver, esophagus, stomach",
        "variant": "rs671 (Glu504Lys)",
        "class_name": "Aldehydes",
    },
    {
        "id": "ADH1B",
        "label": "ADH1B",
        "type": "Enzyme",
        "phase": "I",
        "role": "Activation",
        "detail": "Alcohol dehydrogenase 1B; oxidizes ethanol to acetaldehyde. ADH1B*2 (rs1229984) fast allele; ESCC OR 2.50 in alcohol consumers.",
        "tissue": "liver, stomach",
        "variant": "rs1229984 (His47Arg)",
        "class_name": "Aldehydes",
    },
    {
        "id": "ADH1C",
        "label": "ADH1C",
        "type": "Enzyme",
        "phase": "I",
        "role": "Activation",
        "detail": "Alcohol dehydrogenase 1C (gamma subunit); contributes to ethanol oxidation. rs698 (Ile349Val) modulates catalytic rate.",
        "tissue": "liver, stomach",
        "variant": "rs698 (Ile349Val)",
        "class_name": "Aldehydes",
    },
    {
        "id": "ADH5",
        "label": "ADH5",
        "type": "Enzyme",
        "phase": "I",
        "role": "Detoxification",
        "detail": "Formaldehyde dehydrogenase (class III ADH); cytosolic formaldehyde clearance via S-hydroxymethylglutathione pathway.",
        "tissue": "liver, ubiquitous",
        "class_name": "Aldehydes",
    },
    {
        "id": "FANCD2",
        "label": "FANCD2",
        "type": "Enzyme",
        "role": "Repair",
        "detail": "Fanconi anemia complementation group D2; repairs acetaldehyde-induced DNA interstrand crosslinks (ICLs).",
        "tissue": "bone marrow, ubiquitous",
        "group": "DNA Repair (FA)",
        "class_name": "Aldehydes",
    },
    # Class 12: Dioxins/AhR
    {
        "id": "AHR",
        "label": "AHR",
        "type": "Enzyme",
        "role": "Transcription Factor",
        "detail": "Aryl hydrocarbon receptor; ligand-activated transcription factor. Binds TCDD/dioxin-like compounds and induces CYP1A1/CYP1B1 via XRE elements.",
        "tissue": "liver, lung, skin, immune cells",
        "variant": "rs2066853 (Arg554Lys)",
        "class_name": "Dioxins_AhR",
    },
    {
        "id": "ARNT",
        "label": "ARNT",
        "type": "Enzyme",
        "role": "Transcription Factor",
        "detail": "AhR nuclear translocator (HIF-1beta); obligate co-factor for AhR. Forms AhR-ARNT heterodimer that binds XRE/DRE elements.",
        "tissue": "ubiquitous",
        "variant": "rs2228099 (Ile471Val)",
        "class_name": "Dioxins_AhR",
    },
    {
        "id": "AHRR",
        "label": "AHRR",
        "type": "Enzyme",
        "role": "Transcription Factor",
        "detail": "AhR repressor; negative feedback regulator. cg05575921 CpG hypomethylation is a validated blood-based biomarker for tobacco/TCDD exposure.",
        "tissue": "ubiquitous",
        "class_name": "Dioxins_AhR",
    },
    # Class 14: Chlorinated Solvents
    {
        "id": "CCBL1",
        "label": "CCBL1",
        "type": "Enzyme",
        "phase": "II",
        "role": "Bioactivation",
        "detail": "Cysteine conjugate beta-lyase 1; renal proximal tubule enzyme that bioactivates DCVC to reactive DCVT thiol, causing DNA adducts and VHL mutations. rs2293968/rs2280841/rs2259043/rs941960 tagging SNPs.",
        "tissue": "kidney (proximal tubule)",
        "class_name": "Chlorinated_Solvents",
    },
]


WAVE2_METABOLITE_NODES: list[dict[str, Any]] = [
    # Class 11: Aldehydes
    {
        "id": "Acetaldehyde_int",
        "label": "Acetaldehyde (intracellular)",
        "type": "Metabolite",
        "reactivity": "Very High",
        "detail": "Intracellular acetaldehyde; reactive electrophile that forms DNA adducts and protein cross-links.",
        "class_name": "Aldehydes",
    },
    {
        "id": "Formate",
        "label": "Formate",
        "type": "Metabolite",
        "reactivity": "Low",
        "detail": "Terminal product of formaldehyde oxidation; urinary biomarker of formaldehyde exposure.",
        "class_name": "Aldehydes",
    },
    # Class 12: Dioxins/AhR
    {
        "id": "AhR_ARNT_complex",
        "label": "AhR-ARNT complex",
        "type": "Metabolite",
        "reactivity": "Low",
        "detail": "Active transcription factor heterodimer; binds XRE/DRE elements to induce CYP1A1/CYP1B1. Not a metabolite per se but modeled as an intermediate complex.",
        "class_name": "Dioxins_AhR",
    },
    # Class 13: Dietary N-Nitroso
    {
        "id": "Hydroxymethylnitrosamine",
        "label": "Hydroxymethylnitrosamine",
        "type": "Metabolite",
        "reactivity": "High",
        "detail": "Alpha-hydroxylation product of NDMA/NDEA; proximate carcinogen that spontaneously decomposes to methyldiazonium + formaldehyde.",
        "class_name": "Dietary_NNitroso",
    },
    {
        "id": "Methyldiazonium",
        "label": "Methyldiazonium ion",
        "type": "Metabolite",
        "reactivity": "Very High",
        "detail": "Ultimate reactive alkylating species produced by nitrosamine alpha-hydroxylation. Methylates guanine O6 to form the primary mutagenic lesion for the NDMA branch.",
        "class_name": "Dietary_NNitroso",
    },
    # Class 14: Chlorinated Solvents
    {
        "id": "DCVG",
        "label": "DCVG",
        "type": "Metabolite",
        "reactivity": "Moderate",
        "detail": "S-(1,2-dichlorovinyl)glutathione; GSTT1 conjugation product of TCE. Transported to kidney for further processing.",
        "class_name": "Chlorinated_Solvents",
    },
    {
        "id": "DCVC",
        "label": "DCVC",
        "type": "Metabolite",
        "reactivity": "High",
        "detail": "S-(1,2-dichlorovinyl)-L-cysteine; renal processing product of DCVG. Substrate for CCBL1 beta-lyase bioactivation.",
        "class_name": "Chlorinated_Solvents",
    },
    {
        "id": "Chloral_hydrate",
        "label": "Chloral hydrate",
        "type": "Metabolite",
        "reactivity": "Moderate",
        "detail": "CYP2E1 oxidative metabolite of TCE; hepatotoxic intermediate oxidized to trichloroacetic acid.",
        "class_name": "Chlorinated_Solvents",
    },
    {
        "id": "TCA",
        "label": "TCA",
        "type": "Metabolite",
        "reactivity": "Low",
        "detail": "Trichloroacetic acid; stable urinary biomarker for TCE/PCE exposure.",
        "class_name": "Chlorinated_Solvents",
    },
]


WAVE2_DNA_ADDUCT_NODES: list[dict[str, Any]] = [
    # Class 11: Aldehydes
    {
        "id": "N2_HOMedG",
        "label": "N2-HOMedG",
        "type": "DNA_Adduct",
        "reactivity": "High",
        "detail": "N2-hydroxymethyl-dG; formaldehyde-DNA adduct. ~20-fold increase in ALDH2/ADH5 double-knockout mice.",
        "class_name": "Aldehydes",
    },
    {
        "id": "N2_ethylidene_dG",
        "label": "N2-ethylidene-dG",
        "type": "DNA_Adduct",
        "reactivity": "High",
        "detail": "Acetaldehyde-DNA adduct; forms interstrand crosslinks (ICLs) requiring Fanconi anemia pathway repair.",
        "class_name": "Aldehydes",
    },
    # Class 13: Dietary N-Nitroso
    {
        "id": "O6_methyl_dG",
        "label": "O6-methyl-dG",
        "type": "DNA_Adduct",
        "reactivity": "High",
        "detail": "O6-methyldeoxyguanosine; primary mutagenic lesion from nitrosamine alkylation. Causes G:C to A:T transitions. Repaired by MGMT direct reversal.",
        "class_name": "Dietary_NNitroso",
    },
    # Class 14: Chlorinated Solvents
    {
        "id": "Renal_DNA_damage",
        "label": "Renal DNA damage",
        "type": "DNA_Adduct",
        "reactivity": "High",
        "detail": "DCVC-derived DCVT thiol forms DNA adducts in renal proximal tubule; associated with VHL tumor suppressor mutations in renal cell carcinoma.",
        "class_name": "Chlorinated_Solvents",
    },
]


WAVE2_PATHWAY_NODES: list[dict[str, Any]] = [
    {
        "id": "aldehyde_pathway",
        "label": "Aldehyde Carcinogenesis",
        "type": "Pathway",
        "detail": "Composite pathway covering formaldehyde and acetaldehyde metabolism, DNA adduct formation, and Fanconi anemia repair.",
        "class_name": "Aldehydes",
    },
    {
        "id": "dioxin_pathway",
        "label": "AhR-Mediated Transcriptional Induction",
        "type": "Pathway",
        "detail": "AhR/ARNT-mediated transcriptional induction of CYP1A1/CYP1B1; tumor promotion via epigenetic reprogramming without direct DNA damage.",
        "class_name": "Dioxins_AhR",
    },
    {
        "id": "nitrosamine_pathway",
        "label": "N-Nitroso Compound Activation",
        "type": "Pathway",
        "detail": "CYP2E1/CYP2A6-mediated alpha-hydroxylation pathway for dietary nitrosamines; generates alkylating methyldiazonium ions.",
        "class_name": "Dietary_NNitroso",
    },
    {
        "id": "chlorinated_pathway",
        "label": "Chlorinated Solvent Dual Pathway",
        "type": "Pathway",
        "detail": "Dual metabolic pathway: CYP2E1 oxidative (hepatic) and GSTT1 GSH conjugation bioactivation (renal). The GSH pathway is uniquely a bioactivation route.",
        "class_name": "Chlorinated_Solvents",
    },
]


# ── Edge Data ─────────────────────────────────────────────────────────────

WAVE2_EDGES: list[dict[str, Any]] = [
    # ── Class 11: Aldehydes (13 edges) ────────────────────────────────────
    {"source": "Ethanol", "target": "Acetaldehyde_int", "type": "ACTIVATES",
     "carcinogen": "Acetaldehyde", "evidence": "ADH1B/ADH1C-mediated oxidation of ethanol produces intracellular acetaldehyde; represented explicitly in the source Wave 2 expansion.", "class_name": "Aldehydes"},
    {"source": "ADH1B", "target": "Acetaldehyde_int", "type": "ACTIVATES",
     "carcinogen": "Acetaldehyde", "evidence": "ADH1B oxidizes ethanol to acetaldehyde; *2 (rs1229984) fast allele ESCC OR 2.50 (PMC4122263)", "class_name": "Aldehydes"},
    {"source": "ADH1C", "target": "Acetaldehyde_int", "type": "ACTIVATES",
     "carcinogen": "Acetaldehyde", "evidence": "ADH1C contributes to ethanol oxidation (rs698 Ile349Val)", "class_name": "Aldehydes"},
    {"source": "ALDH2", "target": "Acetaldehyde_int", "type": "DETOXIFIES",
     "carcinogen": "Acetaldehyde", "evidence": "Primary clearance; rs671 ALDH2*2 causes 6-19x acetaldehyde accumulation (PMC4376259)", "class_name": "Aldehydes"},
    {"source": "Acetaldehyde_int", "target": "N2_ethylidene_dG", "type": "FORMS_ADDUCT",
     "carcinogen": "Acetaldehyde", "evidence": "Acetaldehyde forms DNA interstrand crosslinks via N2-ethylidene-dG (PMC5324749)", "class_name": "Aldehydes"},
    {"source": "FANCD2", "target": "N2_ethylidene_dG", "type": "REPAIRS",
     "carcinogen": "Acetaldehyde", "evidence": "Fanconi anemia pathway repairs acetaldehyde-induced ICLs (PMC5324749)", "class_name": "Aldehydes"},
    {"source": "Formaldehyde", "target": "N2_HOMedG", "type": "FORMS_ADDUCT",
     "carcinogen": "Formaldehyde", "evidence": "~20-fold N2-HOMedG increase in ALDH2/ADH5 double-KO mice (PMID:21222454)", "class_name": "Aldehydes"},
    {"source": "ALDH2", "target": "Formaldehyde", "type": "DETOXIFIES",
     "carcinogen": "Formaldehyde", "evidence": "Mitochondrial formaldehyde oxidation to formate (PMC7758861)", "class_name": "Aldehydes"},
    {"source": "ADH5", "target": "Formaldehyde", "type": "DETOXIFIES",
     "carcinogen": "Formaldehyde", "evidence": "Cytosolic formaldehyde dehydrogenase; S-hydroxymethylglutathione pathway (PMC7758861)", "class_name": "Aldehydes"},
    {"source": "ADH5", "target": "Formate", "type": "ACTIVATES",
     "carcinogen": "Formaldehyde", "evidence": "Formaldehyde to S-hydroxymethylglutathione to formate", "class_name": "Aldehydes"},
    {"source": "ALDH2", "target": "Formate", "type": "ACTIVATES",
     "carcinogen": "Formaldehyde", "evidence": "Mitochondrial formaldehyde clearance producing formate", "class_name": "Aldehydes"},
    {"source": "Formaldehyde", "target": "aldehyde_pathway", "type": "PATHWAY",
     "carcinogen": "Formaldehyde", "class_name": "Aldehydes"},
    {"source": "Acetaldehyde", "target": "aldehyde_pathway", "type": "PATHWAY",
     "carcinogen": "Acetaldehyde", "class_name": "Aldehydes"},

    # ── Class 12: Dioxins/AhR (10 edges) ──────────────────────────────────
    {"source": "TCDD", "target": "AHR", "type": "ACTIVATES",
     "carcinogen": "TCDD", "evidence": "TCDD binds AhR with picomolar Kd; displaces HSP90 (PMC3748760)", "class_name": "Dioxins_AhR"},
    {"source": "PCB_126", "target": "AHR", "type": "ACTIVATES",
     "carcinogen": "PCB_126", "evidence": "Dioxin-like PCB; WHO-TEF 0.1 relative to TCDD (PMC3748760)", "class_name": "Dioxins_AhR"},
    {"source": "AHR", "target": "ARNT", "type": "ACTIVATES",
     "carcinogen": "TCDD", "evidence": "Nuclear translocation and dimerization with ARNT", "class_name": "Dioxins_AhR"},
    {"source": "AHR", "target": "AhR_ARNT_complex", "type": "ACTIVATES",
     "carcinogen": "TCDD", "evidence": "AhR-ARNT heterodimerization forming active transcription factor", "class_name": "Dioxins_AhR"},
    {"source": "ARNT", "target": "AhR_ARNT_complex", "type": "ACTIVATES",
     "carcinogen": "TCDD", "evidence": "Obligate co-factor for AhR transcriptional complex", "class_name": "Dioxins_AhR"},
    {"source": "AHR", "target": "CYP1A1", "type": "INDUCES",
     "carcinogen": "TCDD", "evidence": "XRE binding induces CYP1A1; CpG demethylation persists 40+ days (Sci Rep 2016, srep34989)", "class_name": "Dioxins_AhR"},
    {"source": "AHR", "target": "CYP1B1", "type": "INDUCES",
     "carcinogen": "TCDD", "evidence": "Amplifies estrogen/PAH bioactivation via CYP1B1 induction (PMC3748760)", "class_name": "Dioxins_AhR"},
    {"source": "AHRR", "target": "AHR", "type": "INHIBITS",
     "carcinogen": "TCDD", "evidence": "Competes with AhR for ARNT binding; negative feedback loop", "class_name": "Dioxins_AhR"},
    {"source": "TCDD", "target": "dioxin_pathway", "type": "PATHWAY",
     "carcinogen": "TCDD", "class_name": "Dioxins_AhR"},
    {"source": "PCB_126", "target": "dioxin_pathway", "type": "PATHWAY",
     "carcinogen": "PCB_126", "class_name": "Dioxins_AhR"},

    # ── Class 13: Dietary N-Nitroso (9 edges) ─────────────────────────────
    {"source": "NDMA", "target": "Hydroxymethylnitrosamine", "type": "ACTIVATES",
     "carcinogen": "NDMA", "evidence": "CYP2E1 alpha-hydroxylation; confirmed in HepG2-CYP2E1 cells (PMID:40390554)", "class_name": "Dietary_NNitroso"},
    {"source": "CYP2E1", "target": "Hydroxymethylnitrosamine", "type": "ACTIVATES",
     "carcinogen": "NDMA", "evidence": "Primary P450; required for NDMA genotoxicity (PMID:40390554)", "class_name": "Dietary_NNitroso"},
    {"source": "CYP2A6", "target": "NDMA", "type": "ACTIVATES",
     "carcinogen": "NDMA", "evidence": "Secondary activation at higher NDMA concentrations (ATSDR TP-141)", "class_name": "Dietary_NNitroso"},
    {"source": "Hydroxymethylnitrosamine", "target": "Methyldiazonium", "type": "ACTIVATES",
     "carcinogen": "NDMA", "evidence": "Spontaneous decomposition to formaldehyde + methyldiazonium", "class_name": "Dietary_NNitroso"},
    {"source": "Methyldiazonium", "target": "O6_methyl_dG", "type": "FORMS_ADDUCT",
     "carcinogen": "NDMA", "evidence": "Methylates O6-G; causes G:C to A:T transitions (PMID:40390554)", "class_name": "Dietary_NNitroso"},
    {"source": "MGMT", "target": "O6_methyl_dG", "type": "REPAIRS",
     "carcinogen": "NDMA", "evidence": "Direct reversal repair (suicide enzyme mechanism)", "class_name": "Dietary_NNitroso"},
    {"source": "NDEA", "target": "Hydroxymethylnitrosamine", "type": "ACTIVATES",
     "carcinogen": "NDEA", "evidence": "Analogous CYP2E1 alpha-hydroxylation pathway as NDMA", "class_name": "Dietary_NNitroso"},
    {"source": "NDMA", "target": "nitrosamine_pathway", "type": "PATHWAY",
     "carcinogen": "NDMA", "class_name": "Dietary_NNitroso"},
    {"source": "NDEA", "target": "nitrosamine_pathway", "type": "PATHWAY",
     "carcinogen": "NDEA", "class_name": "Dietary_NNitroso"},

    # ── Class 14: Chlorinated Solvents (12 edges) ─────────────────────────
    {"source": "TCE", "target": "Chloral_hydrate", "type": "ACTIVATES",
     "carcinogen": "TCE", "evidence": "CYP2E1 oxidative pathway; hepatic metabolism", "class_name": "Chlorinated_Solvents"},
    {"source": "CYP2E1", "target": "Chloral_hydrate", "type": "ACTIVATES",
     "carcinogen": "TCE", "evidence": "Primary CYP2E1 oxidation of TCE", "class_name": "Chlorinated_Solvents"},
    {"source": "Chloral_hydrate", "target": "TCA", "type": "ACTIVATES",
     "carcinogen": "TCE", "evidence": "Oxidized to trichloroacetic acid; urinary biomarker", "class_name": "Chlorinated_Solvents"},
    {"source": "TCE", "target": "DCVG", "type": "ACTIVATES",
     "carcinogen": "TCE", "evidence": "BIOACTIVATION (not detoxification); GSTT1-active genotype OR 1.88 for RCC (PMID:20663906)", "class_name": "Chlorinated_Solvents"},
    {"source": "GSTT1", "target": "DCVG", "type": "ACTIVATES",
     "carcinogen": "TCE", "evidence": "BIOACTIVATION for TCE (inverted role); GSTT1-active required for renal carcinogenesis. GSTT1-null is PROTECTIVE (OR 0.93) (PMID:20663906)", "class_name": "Chlorinated_Solvents"},
    {"source": "DCVG", "target": "DCVC", "type": "ACTIVATES",
     "carcinogen": "TCE", "evidence": "Renal brush-border processing of DCVG to DCVC", "class_name": "Chlorinated_Solvents"},
    {"source": "CCBL1", "target": "DCVC", "type": "ACTIVATES",
     "carcinogen": "TCE", "evidence": "Beta-lyase generates reactive DCVT thiol from DCVC (PMID:20663906)", "class_name": "Chlorinated_Solvents"},
    {"source": "DCVC", "target": "Renal_DNA_damage", "type": "FORMS_ADDUCT",
     "carcinogen": "TCE", "evidence": "DCVT thiol forms DNA adducts; VHL mutations in RCC (PMID:20663906)", "class_name": "Chlorinated_Solvents"},
    {"source": "PCE", "target": "TCA", "type": "ACTIVATES",
     "carcinogen": "PCE", "evidence": "PCE CYP2E1 oxidation to trichloroacetic acid", "class_name": "Chlorinated_Solvents"},
    {"source": "TCE", "target": "chlorinated_pathway", "type": "PATHWAY",
     "carcinogen": "TCE", "class_name": "Chlorinated_Solvents"},
    {"source": "PCE", "target": "chlorinated_pathway", "type": "PATHWAY",
     "carcinogen": "PCE", "class_name": "Chlorinated_Solvents"},
]


# ── Functions ─────────────────────────────────────────────────────────────


def _all_wave2_node_dicts(
    *,
    class_name: str | None = None,
    include_auxiliary: bool = True,
) -> list[dict[str, Any]]:
    """Return Wave 2 node definition dicts, optionally filtered by class."""
    nodes = (
        WAVE2_CARCINOGEN_NODES
        + WAVE2_ENZYME_NODES
        + WAVE2_METABOLITE_NODES
        + WAVE2_DNA_ADDUCT_NODES
        + WAVE2_PATHWAY_NODES
    )
    if include_auxiliary:
        nodes = nodes + WAVE2_AUXILIARY_NODES
    if class_name is None:
        return nodes
    return [node for node in nodes if node.get("class_name") == class_name]


def _bridge_core_reference_nodes(*, class_name: str | None = None) -> list[Node]:
    """Return minimal core nodes required to make standalone Wave 2 graphs valid."""
    if class_name is None:
        ref_ids = {
            ref_id
            for refs in WAVE2_CROSS_REFERENCES.values()
            for ref_id in refs
        }
    else:
        ref_ids = set(WAVE2_CROSS_REFERENCES.get(class_name, []))
    if not ref_ids:
        return []

    from .expanded_metals import load_core_metallo_reference_graph

    core = load_core_metallo_reference_graph()
    bridge_nodes: list[Node] = []
    for node in core.nodes:
        if node.id in ref_ids:
            bridge_nodes.append(node.model_copy(deep=True))
    return bridge_nodes


def _wave2_node_list(
    *,
    class_name: str | None = None,
    include_auxiliary: bool = True,
    include_bridge_core_refs: bool = False,
) -> list[Node]:
    """Instantiate Wave 2 nodes, optionally filtered by class."""
    nodes: list[Node] = []
    for d in _all_wave2_node_dicts(
        class_name=class_name,
        include_auxiliary=include_auxiliary,
    ):
        ntype = NodeType(d["type"])
        nodes.append(
            Node(
                id=d["id"],
                label=d["label"],
                type=ntype,
                group=d.get("group"),
                iarc=d.get("iarc"),
                phase=d.get("phase"),
                role=d.get("role"),
                detail=d.get("detail"),
                tissue=d.get("tissue"),
                exposure=d.get("exposure"),
                reactivity=d.get("reactivity"),
                variant=d.get("variant"),
            )
        )
    if include_bridge_core_refs:
        existing_ids = {node.id for node in nodes}
        for node in _bridge_core_reference_nodes(class_name=class_name):
            if node.id not in existing_ids:
                nodes.append(node)
                existing_ids.add(node.id)
    return nodes


def _wave2_edge_dicts(*, class_name: str | None = None) -> list[dict[str, Any]]:
    """Return Wave 2 edge dicts, optionally filtered by class."""
    if class_name is None:
        return WAVE2_EDGES
    return [edge for edge in WAVE2_EDGES if edge.get("class_name") == class_name]


def _wave2_edges_for_node_ids(
    node_ids: set[str],
    *,
    class_name: str | None = None,
) -> list[Edge]:
    """Instantiate edges whose endpoints and carcinogen refs exist in ``node_ids``."""
    edges: list[Edge] = []
    for d in _wave2_edge_dicts(class_name=class_name):
        if d["source"] not in node_ids or d["target"] not in node_ids:
            continue
        carcinogen = d.get("carcinogen")
        if carcinogen and carcinogen not in node_ids:
            continue
        etype = EdgeType(d["type"])
        edges.append(
            Edge(
                source=d["source"],
                target=d["target"],
                type=etype,
                carcinogen=carcinogen,
                evidence=d.get("evidence"),
            )
        )
    return edges


def merge_wave2_classes_into(
    core_graph: KnowledgeGraph,
    *,
    class_name: str | None = None,
) -> KnowledgeGraph:
    """Merge Wave 2 nodes and edges into an existing graph.

    Uses setdefault to skip nodes that already exist in the core graph
    (e.g., NDMA, Methyldiazonium, O6_methyl_dG, CYP2E1, CYP1A1), preventing duplication while adding
    genuinely new content.
    """
    wave2_nodes = _wave2_node_list(class_name=class_name)
    node_by_id: dict[str, Node] = {n.id: n for n in core_graph.nodes}
    for node in wave2_nodes:
        node_by_id.setdefault(node.id, node)

    combined_nodes = list(node_by_id.values())
    node_ids = set(node_by_id)

    wave2_edges = _wave2_edges_for_node_ids(node_ids, class_name=class_name)
    existing_edges = {(e.source, e.target, e.type.value) for e in core_graph.edges}
    combined_edges = list(core_graph.edges)

    for edge in wave2_edges:
        edge_sig = (edge.source, edge.target, edge.type.value)
        if edge_sig not in existing_edges:
            combined_edges.append(edge)
            existing_edges.add(edge_sig)

    return KnowledgeGraph(nodes=combined_nodes, edges=combined_edges)


def get_class_profile(class_name: str) -> CarcinogenClassProfile | None:
    """Get profile for a specific Wave 2 class.

    Args:
        class_name: Class name (e.g. ``'Aldehydes'``, ``'Dioxins_AhR'``)

    Returns:
        CarcinogenClassProfile if found, None otherwise
    """
    return WAVE2_CLASS_PROFILES.get(class_name)


def get_all_wave2_classes() -> list[CarcinogenClassProfile]:
    """Get all Wave 2 class profiles."""
    return list(WAVE2_CLASS_PROFILES.values())


def get_class_specific_nodes(class_name: str) -> tuple[list[Node], list[Edge]]:
    """Get nodes and edges for a single Wave 2 class.

    Args:
        class_name: Class name (e.g. ``'Aldehydes'``, ``'Chlorinated_Solvents'``)

    Returns:
        Tuple of (nodes, edges) specific to that class
    """
    nodes = _wave2_node_list(
        class_name=class_name,
        include_bridge_core_refs=True,
    )
    node_ids = {n.id for n in nodes}

    class_edges = _wave2_edge_dicts(class_name=class_name)
    edges: list[Edge] = []
    for d in class_edges:
        if d["source"] not in node_ids or d["target"] not in node_ids:
            continue
        carcinogen = d.get("carcinogen")
        if carcinogen and carcinogen not in node_ids:
            continue
        etype = EdgeType(d["type"])
        edges.append(
            Edge(
                source=d["source"],
                target=d["target"],
                type=etype,
                carcinogen=carcinogen,
                evidence=d.get("evidence"),
            )
        )

    return nodes, edges


def build_single_class_graph(
    class_name: str,
    *,
    include_core: bool = False,
) -> KnowledgeGraph:
    """Build graph for a single Wave 2 class.

    Args:
        class_name: Class name (e.g. ``'Aldehydes'``)
        include_core: If ``True``, merge into core reference graph.
    """
    nodes, edges = get_class_specific_nodes(class_name)
    kg = KnowledgeGraph(nodes=nodes, edges=edges)
    if include_core:
        from .expanded_metals import load_core_metallo_reference_graph
        core = load_core_metallo_reference_graph()
        return merge_wave2_classes_into(core, class_name=class_name)
    return kg


def build_wave2_class_graph(*, include_core: bool = True) -> KnowledgeGraph:
    """Build all Wave 2 class pathways.

    Args:
        include_core: If ``True`` (default), merge into the core reference
            graph. If ``False``, return only Wave 2 nodes and edges.
    """
    if include_core:
        from .expanded_metals import load_core_metallo_reference_graph
        core = load_core_metallo_reference_graph()
        return merge_wave2_classes_into(core)

    nodes = _wave2_node_list(include_bridge_core_refs=True)
    node_ids = {n.id for n in nodes}
    edges = _wave2_edges_for_node_ids(node_ids)
    return KnowledgeGraph(nodes=nodes, edges=edges)
