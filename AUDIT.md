# Audit

Every open issue of the package, in one place. It merges the advisor's own
reviews with three reports of 2026-12-14: a documentation review by another
model (GPT), the QESPACE advisor's check of the conventions against Perez-Mato
et al. (2015), and the needs of `qespace_instrument`.

An issue has an ID, never reused. The maintainer decides what is fixed, and
when. A fixed issue moves to *Closed* with its commit.

| Severity | Meaning |
|---|---|
| **high** | a wrong result without a message, or it blocks another package |
| **medium** | valid input refused, bad input accepted, a misleading interface, or a decision or test that is missing |
| **low** | documentation, clean-up, no wrong result known |

Evidence comes from runs through the public API with `uv run --locked` (Python
3.10, numpy 2.2.6): A1 to A38 at `287e639`, A39 to A44 at `1e0b48e`. Only the
lattice changed in between. The symmetry issues closed since are under *Closed*;
A14 to A16 were run again at `9995b89`.

## Summary

### High (4)

| ID | Issue | Area |
|---|---|---|
| A14 | positions are rounded; two atoms can become one | exactness |
| A28 | the bond list cuts `d_uvw` to integers | bonds |
| A29 | the bond list misses bonds in an oblique cell | bonds |
| A20 | licence and numpy floor don't fit `qespace_instrument` | decision |

### Medium (9)

| ID | Issue | Area |
|---|---|---|
| A11 | operations don't say in which components a vector is | symmetry |
| A24 | a moment the site forbids is kept, with a warning (later) | symmetry |
| A16 | no rule yet for reading a decimal position | exactness |
| A45 | precisions and limits hard-coded outside `config` | package |
| A1 | magnetic atoms aren't first, against the docs | atoms |
| A17 | a default g-tensor fixes the sign of the spin | atoms |
| A33 | an atom with a moment but no spin isn't magnetic | atoms |
| A31 | the import configures logging | package |
| A35 | how changed numbers and names are released | decision |

### Low (14)

| ID | Issue | Area |
|---|---|---|
| A44 | leftovers in the lattice | lattice |
| A15 | moved positions are exact only by rounding | exactness |
| A30 | no name says which cell coordinates belong to (parked) | names |
| A2 | `r` is stored as fractions, returned as floats | docs |
| A3 | stale notes on refactoring | docs |
| A4 | `SG` isn't parametrised | docs |
| A6 | `__init__.py` files in `tests/`, incomplete test tree | tests |
| A36 | smaller errors in `README.md`, `DEV.md`, the diagram | docs |
| R3 | `DEV.md` lost procedures | docs |
| R5 | an unconditional skip stands for a missing test | tests |
| R2 | the graphics hint names an extra that doesn't exist | clean-up |
| R4 | unused imports | clean-up |
| A5 | data files no code reads | clean-up |
| A38 | code and tables outside the scope | clean-up |

## Decisions for the maintainer

**A20. The licence and the numpy floor don't fit `qespace_instrument`.** *high*
- It is GPL-2.0-only and supports numpy ≥ 1.21.3 with Python ≥ 3.10. This
  package is GPL-3.0-or-later, which isn't compatible with GPL-2.0-only, and
  needs numpy ≥ 1.23.3. The Python floor fits.
- It decides whether `qespace_instrument` can import this package at all.
- Fix: one decision for both packages, after checking who holds the rights to
  the inherited code; changing the metadata alone isn't enough. For numpy, one
  side moves its floor.

**A35. How changed numbers and names are released.** *medium*
- The lattice step changed results, a unit and names; A14 and the rest of
  ADR-0002 will do so again.
- `DEV.md` calls everything without a leading underscore public, so removing
  inherited helpers (A38) is a breaking change too.
- Decided for now: nothing is released, so names and units change without
  aliases (maintainer, 2026-12-14). Each such commit says what changed.
- Open, for the time after the first release. Proposal: while the version is
  0.y, each of these raises the minor version, with a before/after example in
  the release message; old names stay as deprecated aliases that keep the old
  unit.

Smaller decisions are named in the issues: A1 (order of atoms), A24 (warning or
error, later), R2 (graphics).

## Lattice and orientation

**A44. Leftovers in the lattice.** *low*
- `get_Q` and `get_angle_between_planes` return `nan` for `nan` input; `get_tth`
  then says that the wavelength is too long.
- `scattering_angle` is a deprecated copy of `get_tth`. Nothing is released, so it
  can go.
- The text form of a `Lattice` ends in `>` instead of `)`; a docstring says
  "constants" for the lattice lengths.
- To watch: `get_tth` refuses a whole array if one point is out of reach. For a
  map `nan` at that point may be more useful.

## Symmetry

**A11. Operations don't say in which components a vector is.** *medium*, CONV-0006, ADR-0002.
- Place: `mSymOp.transform_axial_vec`, `transform_polar_vec`.
- Evidence: they apply W, so they take components along a, b, c. `Crystal`
  turns Cartesian moments correctly. A Cartesian moment given to the operation
  itself comes out wrong in a non-orthogonal lattice.
- Fix: take `m_xyz` with the lattice. An operation alone has no lattice.

**A24. A moment the site forbids is kept, with a warning.** *medium*, CONV-0006.
- Place: `Group.symmetrize`, used by `Crystal`.
- Evidence: an atom on a mirror plane normal to z keeps the moment (1, 0, 1) μ_B,
  where only (0, 0, m) is allowed. The order of the generators made no
  difference in the one case tried.
- Decided for now: it stays a warning, to be reconsidered later (maintainer,
  2026-12-15). The advisor's proposal then: an error that names the site, the
  operation and the allowed moment, since a structure with that moment doesn't
  have the symmetry of the group (CONV-0006).

## Exact arithmetic (ADR-0001)

**A14. Positions are rounded; two atoms can become one.** *high*, CLAUDE.md 4.2.
- Place: `Atom`, its position.
- Evidence: each coordinate becomes the nearest fraction with a denominator
  ≤ 1000, without a message: 0.06975 → 68/975 (off by −6.4·10⁻⁶), 0.20590 →
  202/981 (+1.2·10⁻⁵), 0.0004 → 0 (−4·10⁻⁴). An atom at (0.0004, 0, 0) beside an
  inversion centre gives one atom instead of two.
- Fix: ADR-0001.

**A16. No rule yet for reading a decimal position.** *medium*, ADR-0001, `OPEN:`.
- No rule tried is right in every case; the table is in the ADR. A higher limit
  only moves the failure (maintainer).
- A case with more than one answer, R-SN below: the printed coordinates read
  exactly double the number of Sn atoms, and the symmetry of the site doesn't
  single out 1/3, 2/3.
- A distance to a special position needs the metric: at γ = 60° with edges 1,
  (0.49, 0.49) is closer to (1, 0) than to (0, 0).
- The text `"0.3333"` is rounded like a float, to 1/3; so is 0.33333, which in
  Mn₃Sn gives 2 Sn atoms where the exact reading gives 4 (run at `9995b89`).
- Decided (maintainer, 2026-12-15): kept as written, a float by its shortest
  decimal; a position near a special one gives a warning, never a move. The details
  are in `PLAN.md`, "Now"; ADR-0001 is completed when the step is merged.
- Exact values must be readable from outside too; today `Atom.r` and
  `translation` return floats.

**A15. Moved positions are exact only by rounding.** *low*, CLAUDE.md 6.7.
- Place: `mSymOp.transform_position`.
- Evidence: (1/3, 2/3, 0) as fractions comes back as floats. Inverses are exact
  since `31301e4`.
- Fix: ADR-0001.

**A45. Precisions and limits are hard-coded outside `config`.** *medium*, CLAUDE.md 6.8.
- The maintainer's rule: every precision and limit lives in `config`, so a user can
  set it (2026-12-15).
- Found at `96310c3`:
  - `atom.py`: its own `config = dict(MAX_DENOMINATOR = 1000)`; the absolute
    `1e-10` in `Atom.is_mag`;
  - `symmetry/group.py`: `MAX_GROUP_ORDER = 1024`; `np.allclose` with numpy's
    default tolerances in the check of moments (A24);
  - `crystal.py`: `np.allclose` with numpy's defaults where an atom is looked up by
    its position.
- Fix: each a named variable in `config`, read at call time; the exact-positions
  step (`PLAN.md`).

## Atoms, bonds and names

**A28. The bond list cuts `d_uvw` to integers.** *high*, CLAUDE.md 4.2.
- Place: `Crystal.get_atomic_distances`.
- Evidence: from (0, 0, 0) to (½, ½, ½), cubic, a = 4 Å: `d_xyz` is (2, 2, 2) Å,
  `d_uvw` is (0, 0, 0).
- Fix: only `n_uvw` is an integer triplet.

**A29. The bond list misses bonds in an oblique cell.** *high*
- Evidence: cell 4, 5, 7 Å; 85°, 100°, 115°; atoms at (0.1, 0.2, 0.3) and
  (0.6, 0.7, 0.9), up to 8 Å: 63 entries, 66 by a direct count over ±6 cells.
  Two cubic cells agree (110, 18).
- Likely cause: the range of cells comes from dmax/a, dmax/b, dmax/c instead of
  the spacing of the planes, and is one cell shorter on the positive side.
- Fix: the range from the plane spacings; the direct count is the test.

**A1. Magnetic atoms aren't first, against the docs.** *medium*
- Evidence: P-1, O at (0.3, 0.2, 0.4), Fe at (0.1, 0.15, 0.2) with a moment:
  `atoms_all` is `Fe_0, O_1, O_2, Fe_3`. `Crystal` sorts by coordinates.
- Fix, to be decided: magnetic first (then the code is wrong) or not (then the
  `Crystal` docstring is).

**A17. A default g-tensor fixes the sign of the spin.** *medium*
- The intent: S is a magnitude, so this package needs no convention for
  m = −g μ_B S, which another package holds (maintainer).
- Evidence: `s` accepts −2.5. The default g-tensor is −2, with the Zeeman term
  μ_B S g H in its docstring; that amounts to a spin along the moment.
- Fix: refuse a negative S; move the g-tensor to the package that holds the
  convention, or drop its default.

**A33. An atom with a moment but no spin isn't magnetic.** *medium*
- Evidence: `Atom(m=(0, 0, 1))` with the default `s = 0` has `is_mag` `False`,
  and `atoms_magnetic` of its crystal is empty. No message.
- Fix: magnetic means a moment; or ask for S. To be decided with A17.

**A30. No name says which cell coordinates belong to.** *low*, parked.
- (½, 0, 0) in the parent cell and (1, 0, 0) in a cell doubled along a are the
  same Q, and both would be `Q_hkl`. The package doesn't convert between cells
  yet.
- Reconsider when related cells are implemented (maintainer). The advisor's
  proposal then: `parent_Q_hkl`. Positions change with P⁻¹, (h, k, l) with Pᵀ.

## Package, documentation and tests

**A31. The import configures logging.** *medium*, CLAUDE.md 3.3.2.
- Evidence: the root logger has no handler before
  `import qespace_crystallography` and one to stdout after it. The modules of
  the databases are imported too; whether a table is read wasn't checked.
- Fix: remove the configuration. `qespace_instrument` asks for an import without
  effects.

**A2. `r` is stored as fractions, returned as floats.** *low*. Say so in the `Atom`
docstring; see A16.

**A3. Stale notes on refactoring.** *low*. `ARCHITECTURE.md` says `mSymOp` names a
method `to_str()` and `MSG` has its own algorithm; neither is true. Four
docstrings still say `to_str()` (`group.py`, `magnetic_symmetry.py` twice,
`crystall_space_group.py`).

**A4. `SG` isn't parametrised.** *low*. The docs show `Group[cSymOp]`, the code is
`class SG(Group)`.

**A6. `__init__.py` files in `tests/`, incomplete test tree.** *low*, CLAUDE.md 7.1.
The tree in `ARCHITECTURE.md` omits those in `databases/` and `utils/`. Remove
them all.

**A36. Smaller errors in the documents.** *low*
- `README.md`: the quick start could give its result (4 Cu sites); the tested versions are `OPEN:`.
- `DEV.md`: `uv run --locked pytest` is the check that fails on a stale lock
  file; "wheels only" holds for numpy only; the `compat-matrix` markers it
  mentions are gone from `README.md`.
- `pkg_structure.drawio` still shows parts of SpinW.
- `ARCHITECTURE.md`, not checked: `__mul__` and `inv()` use `self.__class__`; the
  behaviour at the tolerance; no `np.allclose` uses `geometric` yet.
- CLAUDE.md 6.8 doesn't say what "relative" means for an expected zero.

**R3. `DEV.md` lost procedures.** *low*. `b673c89` removed how to move a dependency
floor and shortened the release steps. Decide with the retirement of `DEV.md`.

**R5. An unconditional skip stands for a missing test.** *low*.
`tests/symmetry/test_magnetic_symmetry.py:92`. Write the test.

**R2. The graphics hint names an extra that doesn't exist.** *low*. `GRAPHICS_HINT`
and `tests/markers.py` speak of a `graphics` extra removed in `0e647f3`. Decide
whether this package has graphics at all.

**R4. Unused imports.** *low*. `Union` in `crystal.py`; `numpy`, `pytest`, `Crystal`,
`MSG`, `Atom` in `tests/conftest.py`.

**A5. Data files no code reads.** *low*. `icons.mat` and `symmetry.dat` in
`data_tables/`.

**A38. Code and tables outside the scope.** *low*, CLAUDE.md 3.4.
`utils/functions.py`, `utils/physics.py`, `utils/arrays.make_exc_dtype`, the
spin-wave parts of `utils/linalg.py` (`rot_Rn` is the only use of a propagation
vector and has no caller), the ion, isotope, colour and X-ray tables.

## Reference cases

**R-UB. A mounted crystal in an oblique cell.** From `qespace_instrument`,
calculated again here and by the GPT review with two independent formulas.
a, b, c = 4, 5, 7 Å; α, β, γ = 85°, 100°, 115°; o₁ = (1, 1, 0), o₂ = (−1, 2, 1).

    UB =  1.541866812   1.107158617   0.084070470
         -0.780841855   0.780841855   0.191814423
          0.295722983  -0.295722983   0.887168948     (1/Å)
    det UB = 1.985345436 Å⁻³

| (h, k, l) | \|Q\| (Å⁻¹) | angle from x to y (degrees) | z (Å⁻¹) |
|---|---|---|---|
| (1, 1, 0) | 2.649025 | 0 | 0 |
| (−1, 2, 1) | 2.644845 | 73.3792 | 0 |
| (1, −2, −1) | 2.644845 | −106.6208 | 0 |
| (1, 0, 0) | 1.753431 | −26.8589 | 0.295723 |
| (0.5, 0, 1.25) | 1.539387 | −9.7579 | 1.256823 |

(UB)ᵀ UB = (2π)² G⁻¹ holds for a wrong U as well; only the signed components
show a wrong U.

**R-MSG. Two magnetic groups with anti-translations.** J. M. Perez-Mato et al.,
Annu. Rev. Mater. Res. 45, 217 (2015), DOI 10.1146/annurev-matsci-070214-021008.
Run by the QESPACE advisor at `ba66db5`; the counts found again by the GPT
review.

| | GdMn₂O₅, Tables 1 and 2 | NiO, Table 3 |
|---|---|---|
| group | P_aca2₁ (#29.104) | C_c2/c (#15.90) |
| cell, from the parent | 2a, b, c | 2a, 2b, 2c |
| generators | rows 2, 3, 5 | rows 2, 3, 5 and the three centrings of footnote b |
| operations | 8 | 128 |
| magnetic atoms | 24 (sites of 4, 4, 8, 4, 4) | 32 |
| moments | as in Table 2 | all ±(1, 1, −2), sign cos(2π k·r), k = (½, ½, ½) of the parent |

Row 7 of Table 3 is misprinted: it must read −x, −y, −z + 1/2. As printed, the
operations generate 256, with pure time reversal. Moments in the paper are along
unit vectors (`_abc`). A z component on the first Gd site is forbidden, a test
for A24.

**R-SN. Rounded coordinates, Mn₃Sn.** IUCr guidelines for magnetic structures,
Acta Cryst. B (2024), Table 2, as reported by the GPT review; the paper wasn't
read here. Sn at (0.33333, 0.66667, ¼) read exactly gives 4 Sn atoms; (1/3, 2/3)
gives 2, and so does (0.333332, 0.666666). The package gives 2 today, since it
rounds. The Mn moment (3, 3, 0) along unit vectors at γ = 120° is 3.00 μ_B; taken
as Cartesian it would be 4.24.

## What `qespace_instrument` needs

From its report of 2026-12-14. It wants to drop its own lattice classes and use
this package. Since `1e0b48e`:

| Need | State |
|---|---|
| N1 a lattice from lengths in Å and angles in degrees, any crystal system | yes |
| N2 \|Q\| in Å⁻¹ for arrays of any (h, k, l) | yes |
| N3 UB from two reflections, not perpendicular, any lattice | yes, R-UB within 5·10⁻¹⁰ Å⁻¹ |
| N4 components of (h, k, l) through UB | yes, `hkl2sample` |
| N5 arrays: last axis (h, k, l), any axes before it; one point gives one value | yes |
| N6 UB never old after a change | yes, ADR-0003 |
| N7 clear errors, never a silent `nan` | yes for lattice and orientation; `nan` as (h, k, l), A44 |
| N8 light import, numpy ≥ 1.21.3, GPL-2.0-only | **no**, A20, A31 |

It keeps the lab frame, the angles of the instrument, the resolution, and the
mosaic, size and shape of the sample. The way back from Q_sample to
(h, k, l), needed later, is `sample2hkl`. Open there: who owns the table of d-spacings of monochromator
crystals, this package, `qespace_neutrondata` or the instrument. Its own tests are the last check once
it uses this package.

## Michal
- architecture review
- synthesis of common function in a utils module
- Crystal now has MSG. Would it be of any advantage to allow SG?

## Closed

- **R1.** Commit `7b53cba` isn't green on its own (214 passed, 1 failed); the fix
  is in the next one, `17c1446`. Can't be fixed without rewriting history. A plan
  lists a commit's test changes with the commit that needs them.
- **A7.** Conventions were recorded in `ARCHITECTURE.md`. Now CONV-0001 to
  CONV-0006, merged in `287e639`.
- Lattice and orientation, merged in `1e0b48e`:

  | ID | Was | Commit |
  |---|---|---|
  | A19 | UB stayed old after a parameter was set (high) | `ce8a2e5` |
  | A18 | impossible lattices and orientations were accepted (medium) | `ce8a2e5`, `317cb08` |
  | A9 | UB from two reflections put the second out of the plane (high) | `317cb08` |
  | A26 | `xyz` meant the crystal or the sample frame (medium) | `8c58eaf` |
  | A27 | points below the scattering plane counted as in it (high) | `8c58eaf` |
  | A32 | `lattice_type` refused valid lattices (medium); removed | `8c58eaf` |
  | A10 | angles in radians (medium) | `a94d142` |
  | A8 | docstrings stated a wrong frame (low) | `a94d142` |
- Symmetry, merged in `9995b89`:

  | ID | Was | Commit |
  |---|---|---|
  | A23 | the reader lost translations, as in `1/2+x` (high) | `31301e4` |
  | A21 | a whole-cell anti-translation became time reversal (high) | `31301e4` |
  | A42 | a singular W was accepted, operations could be changed (medium) | `31301e4` |
  | A43 | `x+3/2` and `x+1/2` differed in `cSymOp` (medium) | `31301e4` |
  | A25 | denominators above 6 were refused (medium) | `6d5601d` |
  | A34 | valid entries of W above 1 were refused (medium) | `6d5601d` |
  | A39 | the symmetry of a site was wrong at 1/2 and 1/3 (high) | `55139b9` |
  | A40 | the order of most operations was wrong (high) | `55139b9` |
  | A41 | the order of operations changed from run to run (medium) | `55139b9` |
  | A12 | `symbol_HM` marked every operation as time-reversing (high); removed | `55139b9` |
  | A13 | anti-translations were documented as not working (low) | `55139b9` |
  | A22 | a symmetry that didn't fit the lattice changed moments (high) | `14ab005`, `1e807b7` |
  | A37 | CONV-0006 had no test (medium) | `3d4fd5c` |
