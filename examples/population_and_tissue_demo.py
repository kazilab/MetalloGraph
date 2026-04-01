#!/usr/bin/env python3
"""Demonstration of population pharmacogenomics and tissue-specific subgraphs.

This script demonstrates the new scientific features added to MetalloGraph:
1. Population pharmacogenomics - ancestry-aware allele frequencies and risk assessment
2. Tissue-specific subgraphs - extracting tissue-relevant pathways

Usage::

    python examples/population_and_tissue_demo.py
"""

from __future__ import annotations

from MetalloGraph import (
    GraphEngine,
    KnowledgeGraph,
    Node,
    NodeType,
    Edge,
    EdgeType,
)
from MetalloGraph.population_genomics import (
    Population,
    get_allele_frequencies,
    get_population_risk_profiles,
    calculate_population_risk_score,
    compare_population_risks,
    build_population_aware_panel,
)
from MetalloGraph.tissue_subgraphs import (
    TissueType,
    CancerSite,
    get_genes_by_tissue,
    get_tissue_expression_level,
    extract_tissue_subgraph,
    tissue_metabolism_chain,
    calculate_tissue_metabolism_capacity,
    compare_tissue_metabolism,
    get_metal_cancer_site_associations,
)


def demo_population_genomics():
    """Demonstrate population pharmacogenomics features."""
    print("=" * 60)
    print("POPULATION PHARMACOGENOMICS DEMO")
    print("=" * 60)

    # 1. Get allele frequencies for AS3MT (arsenic metabolism gene)
    print("\n1. AS3MT Allele Frequencies (M287T variant):")
    print("-" * 40)
    freqs = get_allele_frequencies("AS3MT")
    for freq in freqs:
        if "287Thr" in freq.allele:
            print(f"  {freq.population.value}: {freq.frequency:.1%} (n={freq.sample_size})")

    # 2. Compare risk across populations for AS3MT
    print("\n2. AS3MT Risk Profile Comparison:")
    print("-" * 40)
    comparison = compare_population_risks("AS3MT")
    for comp in comparison["comparisons"]:
        print(f"  {comp['population']}: AF={comp['frequency']:.1%}, OR={comp['odds_ratio']}")
    print(f"  Highest risk population: {comparison['max_risk_population']}")

    # 3. Calculate risk score for East Asians
    print("\n3. East Asian Population Risk (AS3MT):")
    print("-" * 40)
    score = calculate_population_risk_score("AS3MT", Population.EAS)
    print(f"  Risk allele: {score['risk_allele']}")
    print(f"  Risk allele frequency: {score['risk_allele_frequency']:.1%}")
    print(f"  Odds ratio: {score['odds_ratio']}")
    print(f"  Population attributable fraction: {score['population_attributable_fraction']:.1%}")
    print(f"  Associated cancers: {', '.join(score['cancer_sites'])}")

    # 4. Get risk profiles for arsenic-related genes
    print("\n4. Arsenic-Related Risk Profiles in East Asians:")
    print("-" * 40)
    profiles = get_population_risk_profiles(
        population=Population.EAS,
        metal="Arsenic"
    )
    for profile in profiles[:3]:  # Show top 3
        print(f"  {profile.gene}: {profile.risk_allele} (AF={profile.risk_allele_frequency:.1%}, OR={profile.odds_ratio})")

    # 5. Build population-aware gene panel
    print("\n5. East Asian Population-Aware Gene Panel:")
    print("-" * 40)
    panel = build_population_aware_panel(Population.EAS)
    high_priority = [n for n in panel.nodes if "Priority: HIGH" in n.detail]
    print(f"  Total genes: {len(panel.nodes)}")
    print(f"  High priority genes: {len(high_priority)}")
    for node in high_priority[:5]:
        print(f"    - {node.id}: {node.detail[:60]}...")


def demo_tissue_subgraphs():
    """Demonstrate tissue-specific subgraph features."""
    print("\n" + "=" * 60)
    print("TISSUE-SPECIFIC SUBGRAPHS DEMO")
    print("=" * 60)

    # Create a sample graph with arsenic metabolism
    engine = GraphEngine()

    # Add arsenic
    engine.add_node(Node(
        id="As",
        label="Arsenic",
        type=NodeType.CARCINOGEN,
        group="Heavy_Metal",
        exposure="Contaminated groundwater, rice, lung",
    ))

    # Add key enzymes with tissue specificity
    enzymes = [
        ("AS3MT", "AS3MT", "liver, kidney", "Methylation"),
        ("CYP1A1", "CYP1A1", "lung, placenta", "Activation"),
        ("CYP1A2", "CYP1A2", "liver", "Activation"),
        ("GSTM1", "GSTM1", "liver, lung", "Detoxification"),
        ("GSTT1", "GSTT1", "liver, kidney", "Detoxification"),
        ("GSTO1", "GSTO1", "liver, kidney", "Reduction"),
    ]

    for gene_id, label, tissue, role in enzymes:
        engine.add_node(Node(
            id=gene_id,
            label=label,
            type=NodeType.ENZYME,
            phase="II" if gene_id != "CYP1A1" and gene_id != "CYP1A2" else "I",
            role=role,
            tissue=tissue,
        ))

    # Add metabolites
    engine.add_node(Node(id="MMA_III", label="MMA(III)", type=NodeType.METABOLITE, reactivity="Very High"))
    engine.add_node(Node(id="MMA_V", label="MMA(V)", type=NodeType.METABOLITE, reactivity="Intermediate"))
    engine.add_node(Node(id="8_OHdG", label="8-OHdG", type=NodeType.DNA_ADDUCT))

    # Add edges
    edges = [
        ("AS3MT", "MMA_V", EdgeType.ACTIVATES),
        ("GSTO1", "MMA_III", EdgeType.ACTIVATES),
        ("MMA_III", "8_OHdG", EdgeType.FORMS_ADDUCT),
        ("GSTM1", "MMA_III", EdgeType.DETOXIFIES),
        ("GSTT1", "MMA_III", EdgeType.DETOXIFIES),
    ]

    for source, target, etype in edges:
        engine.add_edge(Edge(
            source=source,
            target=target,
            type=etype,
            carcinogen="As" if target != "MMA_V" else None,
        ))

    # 1. Get genes by tissue
    print("\n1. Genes Expressed in Liver (high level):")
    print("-" * 40)
    liver_genes = get_genes_by_tissue(TissueType.LIVER, min_level="high")
    print(f"  Found {len(liver_genes)} genes")
    print(f"  Sample: {', '.join(liver_genes[:8])}")

    print("\n2. Expression Level of CYP1A1 in Different Tissues:")
    print("-" * 40)
    for tissue in [TissueType.LUNG, TissueType.LIVER, TissueType.KIDNEY]:
        level = get_tissue_expression_level("CYP1A1", tissue)
        print(f"  {tissue.value}: {level}")

    # 2. Extract tissue subgraphs
    print("\n3. Extracting Liver-Specific Subgraph:")
    print("-" * 40)
    liver_subgraph = extract_tissue_subgraph(engine, TissueType.LIVER)
    print(f"  Nodes: {len(liver_subgraph.nodes)}")
    print(f"  Edges: {len(liver_subgraph.edges)}")

    liver_enzymes = [n for n in liver_subgraph.nodes if n.type == NodeType.ENZYME]
    print(f"  Liver enzymes included: {len(liver_enzymes)}")
    for node in liver_enzymes:
        print(f"    - {node.id}: {node.detail[:50]}...")

    # 3. Tissue metabolism chain
    print("\n4. Tissue-Specific Metabolism Chain for Arsenic:")
    print("-" * 40)

    for tissue in [TissueType.LIVER, TissueType.LUNG]:
        chain = tissue_metabolism_chain(engine, "As", tissue)
        print(f"\n  {tissue.value.upper()}:")
        print(f"    Nodes: {len(chain.node_ids)}")
        print(f"    Activation edges: {len(chain.activation_edges)}")
        print(f"    Detox edges: {len(chain.detox_edges)}")
        print(f"    Adduct edges: {len(chain.adduct_edges)}")

    # 4. Calculate tissue metabolism capacity
    print("\n5. Tissue Metabolism Capacity Scores:")
    print("-" * 40)
    for tissue in [TissueType.LIVER, TissueType.LUNG, TissueType.KIDNEY]:
        capacity = calculate_tissue_metabolism_capacity(engine, tissue, "As")
        print(f"\n  {tissue.value.upper()}:")
        print(f"    Phase I capacity: {sum(capacity.phase_i_capacity.values()):.2f}")
        print(f"    Phase II capacity: {sum(capacity.phase_ii_capacity.values()):.2f}")
        print(f"    DNA repair capacity: {sum(capacity.dna_repair_capacity.values()):.2f}")
        print(f"    Overall risk score: {capacity.overall_risk_score:.2f}")

    # 5. Compare tissues
    print("\n6. Tissue Risk Comparison for Arsenic:")
    print("-" * 40)
    comparison = compare_tissue_metabolism(
        engine,
        "As",
        [TissueType.LIVER, TissueType.LUNG, TissueType.KIDNEY, TissueType.BLADDER]
    )
    print(f"  Highest risk tissue: {comparison['highest_risk_tissue']}")
    print(f"  Lowest risk tissue: {comparison['lowest_risk_tissue']}")
    print("\n  Rankings:")
    for ranking in comparison['tissue_rankings']:
        print(f"    {ranking['tissue']:12s} - Risk: {ranking['risk_score']:.2f}")

    # 6. Cancer site associations
    print("\n7. Cancer Sites Associated with Arsenic:")
    print("-" * 40)
    sites = get_metal_cancer_site_associations("Arsenic")
    for site in sites:
        print(f"  - {site.value}")


def main():
    """Run all demonstrations."""
    print("\n" + "=" * 60)
    print("MetalloGraph Scientific Extensions Demo")
    print("Population Pharmacogenomics + Tissue-Specific Subgraphs")
    print("=" * 60)

    demo_population_genomics()
    demo_tissue_subgraphs()

    print("\n" + "=" * 60)
    print("Demo complete!")
    print("=" * 60)
    print("\nKey Takeaways:")
    print("  - Population-aware risk assessment enables ancestry-specific analysis")
    print("  - Tissue-specific subgraphs focus on relevant enzymes and pathways")
    print("  - Metabolism capacity scores help identify high-risk tissue contexts")
    print("  - Cancer site associations link metals to specific malignancies")


if __name__ == "__main__":
    main()
