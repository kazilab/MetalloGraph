# Contributing to MetalloGraph

Thanks for contributing to MetalloGraph.

This repository is the canonical home for the heavy-metal reference graph and
the quantitative extension modules. New functionality should be added in the
package itself under `MetalloGraph/`, with matching tests and documentation.

## Before You Start

- Use Python 3.10 or newer.
- Work from the package root: `MetalloGraph/`.
- Prefer extras-based installs over ad hoc dependency installs.

Typical setup:

```bash
pip install -e ".[dev]"
```

If your work touches a specific surface, install the relevant extra too:

```bash
pip install -e ".[streamlit]"
pip install -e ".[viewer]"
pip install -e ".[docs]"
pip install -e ".[all]"
```

## Where Changes Should Go

- Core package code: `MetalloGraph/MetalloGraph/`
- Tests: `MetalloGraph/tests/`
- Sphinx docs: `MetalloGraph/docs/`
- Runnable examples: `MetalloGraph/examples/`

Do not add new product functionality to the retired
`exposograph_extensions_complete/` workflow. If you are porting or improving
legacy extension logic, move it into the package and update the package docs
and tests in the same change.

## Development Workflow

1. Create a focused branch.
2. Make the smallest coherent change that solves one problem.
3. Add or update tests for behavior changes.
4. Update documentation for user-facing or API changes.
5. Run the relevant verification commands before opening a PR.

## Verification

Minimum local checks for most changes:

```bash
ruff check .
mypy MetalloGraph/
python -m pytest --override-ini=addopts='' -q
```

If you changed docs:

```bash
pip install -e ".[docs]"
python -m sphinx -b html docs docs/_build/html
```

Documentation build output under `docs/_build/` is generated artifact and
should not be committed.

If you changed package metadata:

```bash
python -m build --sdist --wheel
```

For focused work, run the smallest relevant test subset as well. Examples:

```bash
python -m pytest --override-ini=addopts='' tests/test_flux_engine.py -q
python -m pytest --override-ini=addopts='' tests/test_population_simulation.py -q
python -m pytest --override-ini=addopts='' tests/test_unified_api.py -q
```

## Coding Expectations

- Keep public APIs typed and documented.
- Prefer package-native models and helpers over one-off scripts.
- Preserve backward-compatible behavior where practical, especially for the
  scientific extension modules.
- When changing scientific calculations, document the rationale and update
  validation tests.
- Avoid unrelated refactors in the same change.

## Documentation Expectations

Update documentation when you change:

- installation or dependency behavior
- public APIs
- CLI entrypoints
- scientific assumptions, defaults, or validation behavior
- package structure or migration guidance

At minimum, check whether `README.md`, `docs/quickstart.rst`,
`docs/scientific-extensions.rst`, and the relevant API page need updates.

## Pull Requests

A good pull request should include:

- a clear problem statement
- the intended behavior after the change
- tests or validation evidence
- any scientific or modeling rationale if calculations changed
- notes about backward compatibility or migration impact

If the change ports legacy extension logic, state which legacy module it
replaces and confirm that the package is now the canonical implementation.

## Reporting Issues

When filing a bug, include:

- what you ran
- the expected result
- the actual result
- traceback or error output if available
- sample input or reproduction steps

## Questions

For project-specific questions, use the contact listed in the repository
README: `metallograph@kazilab.se`.
