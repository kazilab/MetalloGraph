"""Demonstration of Oxidative Stress Biomarkers and Expanded Metal Coverage.

This script demonstrates:
1. Oxidative stress biomarker database and ROS pathway analysis
2. Expanded metal coverage (Pb, Hg, Co, Sb) with IARC classifications
3. Integration of oxidative stress with metal metabolism pathways
4. Co-exposure analysis for multiple metals
"""

import MetalloGraph as mg

print("=" * 70)
print("MetalloGraph: Oxidative Stress and Expanded Metals Demo")
print("=" * 70)

# ── Section 1: Oxidative Stress Biomarkers ────────────────────────────────

print("\n" + "─" * 70)
print("1. OXIDATIVE STRESS BIOMARKERS")
print("─" * 70)

# Show all biomarker types
print("\nBiomarker Categories:")
for marker_type in mg.OSMarkerType:
    markers = mg.get_markers_by_type(marker_type)
    print(f"  • {marker_type.value}: {len(markers)} markers")

# Show specific markers for Arsenic
print("\nArsenic-Associated Oxidative Stress Markers:")
arsenic_markers = mg.get_markers_by_metal("Arsenic")
for marker in arsenic_markers[:5]:
    print(f"  • {marker.id}: {marker.name}")
    print(f"    Type: {marker.marker_type.value}")
    print(f"    Detection: {marker.detection_method}")
    print(f"    Sample: {marker.sample_matrix}")

# Get recommended panel for a metal
print("\nRecommended Oxidative Stress Panel for Cadmium:")
cadmium_panel = mg.get_recommended_os_panel("Cadmium")
for marker_id in cadmium_panel:
    marker = mg.get_os_marker(marker_id)
    if marker:
        print(f"  • {marker_id}: {marker.name}")

# ── Section 2: ROS Generation Pathways ─────────────────────────────────────

print("\n" + "─" * 70)
print("2. METAL-INDUCED ROS GENERATION PATHWAYS")
print("─" * 70)

for metal in ["Arsenic", "Cadmium", "Chromium", "Lead", "Mercury", "Cobalt"]:
    pathways = mg.get_ros_pathways(metal)
    print(f"\n{metal}:")
    print(f"  Fenton Chemistry: {'Yes' if mg.requires_fenton_chemistry(metal) else 'No'}")
    print(f"  ROS Pathways: {len(pathways)}")
    for pathway in pathways[:2]:  # Show first 2
        print(f"    • {pathway.primary_ros.value}")
        print(f"      Mechanism: {pathway.generation_mechanism[:50]}...")
        print(f"      Compartment: {pathway.cellular_compartment}")

# Antioxidant response patterns
print("\nAntioxidant Response Patterns:")
for metal in ["Arsenic", "Cadmium", "Chromium"]:
    response = mg.get_antioxidant_response(metal)
    print(f"\n  {metal}:")
    print(f"    SOD: {response.get('SOD', 'unknown')}")
    print(f"    CAT: {response.get('CAT', 'unknown')}")
    print(f"    GPx: {response.get('GPx', 'unknown')}")
    print(f"    GSH: {response.get('GSH', 'unknown')}")

# ── Section 3: Expanded Metal Coverage ──────────────────────────────────────

print("\n" + "─" * 70)
print("3. EXPANDED METAL COVERAGE (Pb, Hg, Co, Sb)")
print("─" * 70)

# Show all expanded metals
print("\nExpanded Metal Profiles:")
metals = mg.get_all_expanded_metals()
for metal in metals:
    print(f"\n  {metal.name} ({metal.symbol}):")
    print(f"    Atomic Number: {metal.atomic_number}")
    print(f"    IARC Group: {metal.iarc_group.value}")
    print(f"    Half-life: {metal.half_life_days} days")
    print(f"    Primary Targets: {', '.join(metal.target_organs[:3])}")
    print(f"    Metabolism Genes: {', '.join(metal.metabolism_genes[:3])}")

# Lead profile details
lead = mg.get_metal_profile("Lead")
print(f"\n  Lead (Pb) Detailed Profile:")
print(f"    Primary Exposure Routes: {', '.join(lead.primary_exposure_routes[:2])}")
print(f"    Key Health Effects: {', '.join(lead.key_health_effects[:3])}")
print(f"    Oxidative Stress: {lead.oxidative_stress_mechanism[:60]}...")
print(f"    Epigenetic Effects:")
for effect in lead.epigenetic_effects:
    print(f"      • {effect}")

# Mercury profile details
mercury = mg.get_metal_profile("Mercury")
print(f"\n  Mercury (Hg) Detailed Profile:")
print(f"    Detoxification: {mercury.detoxification_pathway}")
print(f"    Protective Genes: {', '.join([g for g in mercury.metabolism_genes if 'SELEN' in g or 'SEPP' in g])}")

# Cobalt profile details
cobalt = mg.get_metal_profile("Cobalt")
print(f"\n  Cobalt (Co) Detailed Profile:")
print(f"    Unique Mechanism: Hypoxia mimicry via HIF-1α stabilization")
print(f"    HIF Pathway Genes: {', '.join([g for g in cobalt.metabolism_genes if 'HIF' in g or 'EGLN' in g])}")

# IARC groupings
print(f"\nMetals by IARC Classification:")
for group in [mg.IARCGroup.GROUP_2A, mg.IARCGroup.GROUP_2B]:
    metals_in_group = mg.get_metals_by_iarc_group(group)
    print(f"  {group.value}: {', '.join([m.name for m in metals_in_group])}")

# ── Section 4: Oxidative Stress Risk Scoring ───────────────────────────────

print("\n" + "─" * 70)
print("4. OXIDATIVE STRESS RISK SCORING")
print("─" * 70)

# Calculate risk score for high exposure scenario
biomarkers_high = {
    "MDA": 5.5,  # Elevated MDA
    "8-OHdG": 75.0,  # Elevated DNA oxidation
}

risk = mg.calculate_os_risk_score(
    metal="Arsenic",
    exposure_duration_days=730,  # 2 years
    biomarker_levels=biomarkers_high
)

print("\nRisk Assessment (High Biomarker Levels):")
print(f"  Metal: {risk['metal']}")
print(f"  ROS Generation Pathways: {risk['ros_generation_pathways']}")
print(f"  Fenton Chemistry: {'Yes' if risk['fenton_chemistry'] else 'No'}")
print(f"  Elevated Markers: {', '.join(risk['elevated_markers']) if risk['elevated_markers'] else 'None detected'}")
print(f"  Risk Score: {risk['total_os_risk_score']}")
print(f"  Risk Category: {risk['risk_category'].upper()}")

# ── Section 5: Co-Exposure Analysis ────────────────────────────────────────

print("\n" + "─" * 70)
print("5. CO-EXPOSURE ANALYSIS")
print("─" * 70)

# Analyze arsenic-antimony co-exposure
print("\nArsenic + Antimony Co-Exposure:")
co_exp = mg.get_co_exposure_profile(["Arsenic", "Antimony"])
if co_exp['co_exposure_scenarios']:
    for scenario in co_exp['co_exposure_scenarios']:
        print(f"  Scenario: {scenario['scenario']}")
else:
    print("  No specific co-exposure scenario documented")

# Analyze lead-cadmium co-exposure
print("\nLead + Cadmium Co-Exposure:")
co_exp2 = mg.get_co_exposure_profile(["Lead", "Cadmium"])
if co_exp2['co_exposure_scenarios']:
    for scenario in co_exp2['co_exposure_scenarios']:
        print(f"  Scenario: {scenario['scenario']}")
else:
    print("  No specific co-exposure scenario documented")

# Shared transporters
print(f"\n  Shared Transporters (As+Sb): {', '.join(co_exp['shared_transporters'][:5])}")

# ── Section 6: Knowledge Graph Integration ─────────────────────────────────

print("\n" + "─" * 70)
print("6. KNOWLEDGE GRAPH INTEGRATION")
print("─" * 70)

# Build expanded metal graph
expanded_graph = mg.build_expanded_metal_graph()
print(f"\nExpanded Metal Graph:")
print(f"  Nodes: {len(expanded_graph.nodes)}")
print(f"  Edges: {len(expanded_graph.edges)}")
print(f"  Node Types: {len(set(n.type.value for n in expanded_graph.nodes))} categories")

# Build oxidative stress marker graph
os_graph = mg.build_os_marker_graph("Cadmium")
print(f"\nCadmium Oxidative Stress Graph:")
print(f"  Nodes: {len(os_graph.nodes)}")
print(f"  Edges: {len(os_graph.edges)}")

# Show node breakdown
metal_nodes = [n for n in expanded_graph.nodes if n.group == "Heavy_Metal"]
enzyme_nodes = [n for n in expanded_graph.nodes if n.type.value == "Enzyme"]
print(f"\n  Breakdown:")
print(f"    Metal Nodes: {len(metal_nodes)}")
print(f"    Enzyme Nodes: {len(enzyme_nodes)}")

# ── Section 7: Integration with Oxidative Stress Module ───────────────────

print("\n" + "─" * 70)
print("7. OXIDATIVE STRESS INTEGRATION")
print("─" * 70)

for metal in ["Lead", "Mercury", "Cobalt"]:
    integration = mg.get_expanded_metal_os_integration(metal)
    print(f"\n  {metal}:")
    print(f"    Primary OS Mechanism: {integration['primary_os_mechanism'][:60]}...")
    print(f"    ROS Pathways: {integration['ros_pathways']}")
    print(f"    Recommended Markers: {', '.join(integration['recommended_markers'][:3])}")
    if integration['epigenetic_effects']:
        print(f"    Epigenetic Effects: {len(integration['epigenetic_effects'])} documented")

# ── Summary ────────────────────────────────────────────────────────────────

print("\n" + "=" * 70)
print("DEMO COMPLETE")
print("=" * 70)
print("\nNew Features Demonstrated:")
print("  ✓ 21 oxidative stress biomarkers across 8 categories")
print("  ✓ Metal-specific ROS generation pathways (Fenton, redox cycling)")
print("  ✓ 4 expanded metals with IARC classifications (Pb, Hg, Co, Sb)")
print("  ✓ Comprehensive metal profiles with target organs and metabolism")
print("  ✓ Co-exposure analysis for occupational/environmental scenarios")
print("  ✓ Oxidative stress risk scoring with biomarker integration")
print("  ✓ Knowledge graph construction with full metal coverage")
print("\nModules Available:")
print("  • MetalloGraph.oxidative_stress - OS biomarkers and pathways")
print("  • MetalloGraph.expanded_metals - Pb, Hg, Co, Sb coverage")
