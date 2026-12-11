# Developer guide

Commands, dependencies, versioning rules and the release procedure of `qespace_crystallography`.
The code structure and conventions are in [ARCHITECTURE.md](ARCHITECTURE.md).

All commands run from the repository root. The project is managed with
[uv](https://docs.astral.sh/uv/) only: no `pip`, and `python` is not on the PATH, so use `uv run`.

## Environment

| Command | Purpose |
|---|---|
| `uv sync` | Install the `dev` group (pytest, scipy, spglib) into `.venv` |
| `uv run pytest` | Run the test suite in the locked environment |
| `uv lock` | Update `uv.lock` after editing dependencies in `pyproject.toml` |
| `uv lock --upgrade-package numpy` | Move one locked package to its newest allowed version |

## Dependencies

| Where | Contents | Rule |
|---|---|---|
| `[project] dependencies` | `numpy` | The core is computational: nothing else is required |
| `[dependency-groups] dev` | pytest, scipy, spglib | Development only: scipy for reference values in tests, spglib for preparing reference data for tests; neither is imported by the package |

Pins: floors (`>=`) on tested versions, no upper caps. Ask before adding any dependency (CLAUDE.md 5.2).

## Compatibility checks

The locked environment, what `uv.lock` pins:

```bash
uv run pytest
```

Any Python × numpy: an isolated environment, independent of `uv.lock`, with wheels only:

```bash
uv run --no-project --isolated --python 3.13 --no-build-package numpy --with "numpy==2.2.6" --with pytest --with scipy --with-editable . pytest -q
```

`scripts/compat_matrix.py` runs this for a range of Pythons and numpy versions
(`uv run --no-project --python 3.12 python scripts/compat_matrix.py --list`).
OPEN: it writes its table between `compat-matrix` markers in `README.md`, which the README no longer has;
decide whether the matrix is kept, and where. No CI is set up yet (OPEN).

Run cells one after another: parallel runs race in the uv cache on Windows. Keep environment paths
short: deep paths break loading numpy DLLs.

A behaviour that differs between versions gets a test in the `numpy 1/2 compatibility` section of the
test file mirroring the module. A known break that is not fixed yet is a strict xfail with the reason,
conditioned on the versions where it applies.

## Versioning

Versions follow [Semantic Versioning](https://semver.org): `MAJOR.MINOR.PATCH`, set in `pyproject.toml`
with `uv version`. The public interface is everything importable without a leading underscore, plus the
physics of the results: conventions, units and normalization.

| Bump | When |
|---|---|
| **MAJOR** | Incompatible change of the public interface, or changed results beyond numerical noise from a change of convention. Removal of deprecated features. |
| **MINOR** | New backward-compatible functionality. Dropping support of a Python or numpy version. Deprecations. Physics corrections of wrong results, noted in the release message. |
| **PATCH** | Backward-compatible bug fixes, numerical stability fixes within tolerance, performance, documentation, tests, widened dependency support. |

While the version is `0.y.z` the public interface is not stable: breaking changes bump **MINOR**,
everything else bumps **PATCH**. Every release message lists breaking changes first.

## Releases

Releases are git tags `vX.Y.Z` on `main`, made by the maintainer. Before a release:

1. `uv run pytest` passes on an up-to-date `main`.
2. `uv version --bump <level>` (never edit the version by hand: `uv.lock` would fall behind).
3. Update `CITATION.cff`: `version` to the output of `uv version --short`, and `date-released`.
4. Commit, then tag with an annotated tag whose message lists breaking changes first.

## Rules established during development

- **Tests mirror the package**: `qespace_crystallography/<pkg>/<module>.py` is tested in
  `tests/<pkg>/test_<module>.py`; see [Test structure](ARCHITECTURE.md#test-structure).
- **Known bugs are strict xfails** with the reason, not deleted or loosened tests.
- **Numerical checks** are relative to the scale of the checked object and use
  `qespace_crystallography.config.tolerances`; see [Numerical tolerances](ARCHITECTURE.md#numerical-tolerances-configpy).
- **numpy 1/2**: store integer arrays with an explicit dtype when they are hashed via bytes, convert
  numpy scalars before `Fraction`, do not rely on which duplicate `np.unique` keeps, and keep numpy
  scalar reprs (`np.float64(1.0)`) out of strings, labels and hashes.
