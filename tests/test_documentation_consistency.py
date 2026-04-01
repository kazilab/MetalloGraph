"""Guardrails against drift between docs and bundled graph builders."""

from pathlib import Path

from MetalloGraph import build_full_legends_graph, load_heavy_metal_reference_graph


REPO_ROOT = Path(__file__).resolve().parents[1]


def _read(relpath: str) -> str:
    return (REPO_ROOT / relpath).read_text(encoding="utf-8")


def test_reference_graph_counts_match_documented_user_facing_values() -> None:
    showcase = build_full_legends_graph()
    heavy_metal_reference = load_heavy_metal_reference_graph()

    assert len(showcase.nodes) == 96
    assert len(showcase.edges) == 102
    assert len(heavy_metal_reference.nodes) == 122
    assert len(heavy_metal_reference.edges) == 144

    readme = _read("README.md")
    docs_index = _read("docs/index.rst")
    quickstart = _read("docs/quickstart.rst")
    scientific_extensions = _read("docs/scientific-extensions.rst")

    assert f"**{len(showcase.nodes)} nodes**" in readme
    assert f"**{len(showcase.edges)} edges**" in readme
    assert f"**{len(heavy_metal_reference.nodes)} nodes**" in readme
    assert f"**{len(heavy_metal_reference.edges)} edges**" in readme

    assert f"**{len(heavy_metal_reference.nodes)} nodes**" in docs_index
    assert f"**{len(heavy_metal_reference.edges)} edges**" in docs_index

    assert f"{len(showcase.nodes)}-node" in quickstart
    assert f"{len(heavy_metal_reference.nodes)}-node" in quickstart

    assert f"{len(showcase.nodes)}-node" in scientific_extensions
    assert f"{len(heavy_metal_reference.nodes)}-node" in scientific_extensions
