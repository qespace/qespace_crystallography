# Plan

1. [x] Borrow CLAUDE.md from established projects.
2. [x] Clean up pyproject.toml
3. [ ] Crawl over the package and finalize cleanup. **Now**, below.

## Now: finish the trim from spinwaves

**Goal.** The package imports, and `uv run pytest` runs and passes, with no
spin-wave leftovers in the code, the tests and the docs. Nothing new is built
and no behaviour of the remaining crystallography changes.

**Branch:** `chore/trim-leftovers`, in a worktree under `.claude/worktrees/`,
cut from `main` (CLAUDE.md 11.2).

**Starting point** (`main` at the commit of this plan): `uv run pytest` stops
at collection, as `qespace_crystallography/__init__.py` imports the removed
module `.spinw`. On a scratch copy with only that import and the `SpinW` /
`Coupling` imports in the test helpers removed: 210 passed, 1 skipped,
1 failed (`tests/test_init.py`), 1 collection error (`tests/test_crystal.py`).

### Rules for this step

1. Delete code or a test only when this plan lists it: its subject (spin
   waves, exchange couplings, the LSWT model) left the package. Never delete
   or loosen a test because it fails (CLAUDE.md 7.4). A remaining test that
   fails for another reason becomes a strict `xfail` with the reason, and is
   reported.
2. Change no computed result and no public name that this plan doesn't list.
3. Touch only the files listed below. If anything else seems needed, stop and
   report.
4. Each commit is green on its own: `uv run pytest`, numbers in the report.
   Commit 1 is the first one that can be green; before it nothing collects.

### Commits

1. `refactor!: remove the spin-wave model leftovers`
   - `qespace_crystallography/__init__.py`: drop `from .spinw import SpinW, Coupling`
     and the commented-out plotting imports.
   - `qespace_crystallography/crystal.py`: drop `Crystal.is_respectful_DMI`
     and the `Coupling` import; the leftover comment `# from spinwaves import atom`.
   - `qespace_crystallography/utils/symmetry.py`: drop `transform_coupling`
     and its import of `..coupling`; keep `transform_atom`.
   - `tests/conftest.py`: drop the `fm_chain` fixture and the `SpinW` /
     `Coupling` imports.
   - `tests/helpers.py`: drop `fm_chain`, `afm_chain`, `reference_Qhkl`,
     `lswt_invariants`; keep `assert_no_numpy_scalar_repr`.
   - `tests/test_crystal.py`: drop `test_crystal_couplings` and the `Coupling`
     import.
   - `tests/utils/test_symmetry.py`: drop the tests of `transform_coupling`.
   - Body: list every removed public name; footer
     `BREAKING CHANGE: removes SpinW, Coupling, Crystal.is_respectful_DMI and
     utils.symmetry.transform_coupling`.
2. `fix: point config and import test at this package`
   - `qespace_crystallography/config.py`: the `import spinwaves.config` becomes
     this package's own module.
   - `tests/test_init.py`: the subprocess imports `qespace_crystallography`,
     not `spinwaves`.
3. `chore: remove spglib database wrapper and stray spinwaves files`
   (rests on the decision that spglib is a dev tool for preparing test data,
   never imported by the package)
   - delete `qespace_crystallography/databases/implement_spglib.py`, its
     commented-out import in `databases/__init__.py`, and the stub
     `tests/databases/test_implement_spglib.py`;
   - delete `qespace_crystallography/data_tables/spglib_SGnames.dat` and
     `spglib_MSGnames.dat` (only that module reads them);
   - delete `spinwaves_app.py` and `setup.py.bak`.
4. `docs: rename spinwaves to qespace_crystallography in docstrings and messages`
   - text only, in the package and test modules that still say `spinwaves`,
     `spinwaves.<module>` or `SpinW` where they mean this package (e.g.
     `utils/linalg.py`, `utils/graphics.py`, the test module docstrings),
     and `scripts/compat_matrix.py`. Citations of the SpinW paper as a
     source of an equation stay.
   - Check: `git grep -n spinwaves -- qespace_crystallography tests scripts`
     shows nothing but kept citations, listed in the report.
5. `docs: describe qespace_crystallography in README, ARCHITECTURE, DEV and CITATION`
   - `README.md`: drop the `# Old` spinwaves part; keep install, usage and
     compatibility only where true for this package now.
   - `ARCHITECTURE.md`: module map and test tree as they are after commits 1–4.
   - `DEV.md`: dependency groups and commands as in the current
     `pyproject.toml` (no `graphics` group, `dev` = pytest, scipy, spglib, no
     Python limit); drop the LSWT regression-data rule; repository URLs.
   - `CITATION.cff`: title, URL and abstract of this package.
   - Write a missing fact as `OPEN:` rather than guess it.

### Not in this step

- Logging configured at import (`__init__.py`, against CLAUDE.md 3.3.2).
- `__init__.py` files in `tests/` (against CLAUDE.md 7.1); the tests import
  `..helpers` relatively, so their removal needs a decision on how tests share
  helpers.
- Functions outside the scope (CLAUDE.md 3.4) that are not spin-wave model
  leftovers: `utils/functions.py` (peak shapes), `utils/physics.py`
  (`bose_occupation`), `utils/arrays.make_exc_dtype`, and the LSWT-oriented
  parts of `utils/linalg.py` (`hermitian_eig`, `regularized_cholesky`, `DMI`,
  `dipolar`, `rot_Rn`, `rot_Rodrigues_complex`, `perp_matrix`, `perp_part`).
- Data tables for ions, form factors, isotopes and colours (they move to
  `qespace_neutrondata`).

### Report (CLAUDE.md 1.3.5)

`git log --oneline main..chore/trim-leftovers`; `uv run pytest` numbers after
each commit; every deleted test by name; every new `xfail` with its reason;
the `git grep` of commit 4; `git diff main...chore/trim-leftovers`.
