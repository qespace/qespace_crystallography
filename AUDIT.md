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
3.10, numpy 2.2.6), between `dfae0d7` and `287e639`. The code and tests didn't
change in between, so all of it holds for `287e639`.

## Summary

### High (10)

| ID | Issue | Area |
|---|---|---|
| A9 | UB from two reflections puts the second out of the plane | lattice |
| A19 | UB stays old when a lattice parameter is changed | lattice |
| A27 | every point below the scattering plane counts as in it | lattice |
| A22 | a symmetry that doesn't fit the lattice changes moments | symmetry |
| A21 | an anti-translation by a whole cell becomes time reversal | symmetry |
| A23 | the reader of operations loses a term | symmetry |
| A14 | positions are rounded; two atoms can become one | exactness |
| A28 | the bond list cuts `d_uvw` to integers | bonds |
| A29 | the bond list misses bonds in an oblique cell | bonds |
| A20 | licence and numpy floor don't fit `qespace_instrument` | decision |

### Medium (15)

| ID | Issue | Area |
|---|---|---|
| A10 | angles are returned in radians, against CONV-0002 | lattice |
| A18 | impossible lattices and orientations are accepted | lattice |
| A26 | `xyz` means the crystal or the sample frame | lattice |
| A32 | `lattice_type` refuses valid lattices | lattice |
| A11 | operations don't say in which components a vector is | symmetry |
| A24 | a moment the site forbids is kept, with a warning | symmetry |
| A25 | denominators above 6 are refused | symmetry |
| A34 | valid operations with an entry above 1 are refused | symmetry |
| A16 | no rule yet for reading a decimal position | exactness |
| A1 | magnetic atoms aren't first, against the docs | atoms |
| A17 | a default g-tensor fixes the sign of the spin | atoms |
| A33 | an atom with a moment but no spin isn't magnetic | atoms |
| A31 | the import configures logging | package |
| A35 | how changed numbers and names are released | decision |
| A37 | the six accepted CONVs have no tests | tests |

### Low (16)

| ID | Issue | Area |
|---|---|---|
| A8 | lattice docstrings state a frame the code doesn't use | lattice |
| A12 | `symbol_HM` is incomplete | symmetry |
| A13 | anti-translations are documented as not working, but work | symmetry |
| A15 | inverses and moved positions are exact only by rounding | exactness |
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
- Fixing A9 and A14 changes results, A10 changes a unit, ADR-0002 renames. An
  old call that silently returns degrees instead of radians is off by 57.3.
- `DEV.md` calls everything without a leading underscore public, so removing
  inherited helpers (A38) is a breaking change too.
- Decided for now: nothing is released, so names and units change without
  aliases (maintainer, 2026-12-14). Each such commit says what changed.
- Open, for the time after the first release. Proposal: while the version is
  0.y, each of these raises the minor version, with a before/after example in
  the release message; old names stay as deprecated aliases that keep the old
  unit.

Smaller decisions are named in the issues: A1 (order of atoms), A24 (warning or error), R2 (graphics). ADR-0002 leaves open
whether `mSymOp.str` stays.

## Lattice and orientation

**A9. UB from two reflections puts the second out of the plane.** *high*, CONV-0005.
- Place: `LatticeOriented(..., orientation=(hkl1, hkl2))`.
- Evidence: o₁ = (1, 1, 0), o₂ = (0, 1, 2), cubic, a = 4 Å: o₂ gets z = 0.41 Å⁻¹
  instead of 0. Against the reference case R-UB below, UB is off by up to
  0.0098 Å⁻¹. Of 1963 random pairs in that cell 1958 are wrong, and in 621 o₂
  is at y < 0.
- Cause: `constructU` turns about x by the angle between the second vector and
  its projection on the plane. That is right only for perpendicular vectors.
- Fix: the rule of CONV-0005. The test uses R-UB; a cubic cell hides the error.

**A27. Every point below the scattering plane counts as in it.** *high*, CLAUDE.md 6.8.
- Place: `LatticeOriented.is_in_scattering_plane`.
- Evidence: cubic, a = 4 Å, o₁ = (1, 0, 0), o₂ = (0, 1, 0): (0, 0, −1), with
  z = −1.571 Å⁻¹, gives `True`. The test is z < 10⁻⁷, not |z|.
- Fix: |z| relative to |Q|, with a tolerance from the config. The test stays in
  this package (maintainer, 2026-12-14); `qespace_instrument` plans its own,
  since what counts as "in the plane" depends on the instrument.

**A10. Angles are returned in radians.** *medium*, CONV-0002.
- Place: `get_tth`, `scattering_angle` (deprecated), `get_angle_between_planes`.
- Evidence: (1, 2, −1), λ = 1.5 Å in the cell 3.1, 4.7, 5.3 Å; 81°, 97°, 113°:
  1.13423, which is 2θ = 64.986°.
- Fix: degrees; released as A35 says.

**A18. Impossible lattices and orientations are accepted.** *medium*, CLAUDE.md 6.6.
- Evidence: angles (60°, 60°, 170°) give a volume of `nan`. Parallel
  reflections (1, 1, 0), (2, 2, 0) give a UB, and so does o₁ = (0, 0, 0).
  Negative lengths are refused.
  U = diag(1, 1, −1) is accepted, which is no rotation. One reflection alone
  is documented to go along +z, but (0, 0, −1) goes along −z.
- Fix: an error that names the cause, also for infinite values and nearly
  parallel reflections.

**A19. UB stays old when a lattice parameter is changed.** *high*, ADR-0003.
- Place: the setters `a`, `b`, `c`, `alpha`, `beta`, `gamma`, in
  `LatticeOriented`; `lattice_parameters` and the matrices, which can be changed
  in place in any lattice.
- Evidence: cubic, a = 4 Å, o₁ = (1, 0, 0), o₂ = (0, 1, 0), then `lattice.a = 8`:
  |Q| of (1, 0, 0) is 0.785 Å⁻¹ by `get_Q`, right, and 1.571 by `hkl2xyz`, old.
  `lattice.A[0, 0] = 99` is accepted. In a crystal with a 4-fold axis `a = 5`
  is accepted, with b = 4 (see A22).
- Fix: a lattice is fixed once it is made, and a change gives a copy
  (maintainer, 2026-12-14; ADR-0003).

**A26. `xyz` means the crystal or the sample frame.** *medium*, ADR-0002.
- Place: `hkl2xyz`, `uvw2xyz`, `xyz2hkl`, `xyz2uvw`, replaced in
  `LatticeOriented` with the same docstrings.
- Evidence: cubic, a = 4 Å, o₁ = (0, 1, 0), o₂ = (1, 0, 0): (0, 1, 0) gives
  (0, 1.571, 0) in `Lattice` and (1.571, 0, 0) Å⁻¹ in `LatticeOriented`.
- Fix: `_xyz` is always the crystal frame; add `hkl2sample` and `uvw2sample`.

**A32. `lattice_type` refuses valid lattices.** *medium*
- Evidence: a `ValueError` for (4, 5, 5 Å; 90°, 90°, 90°), (4, 5, 4; 90, 100, 90)
  and (4, 5, 6; 80, 80, 100). Equal parameters by accident, or a tetragonal
  axis other than c, aren't foreseen.
- Fix: remove the property (maintainer, 2026-12-14).

**A8. Lattice docstrings state a frame the code doesn't use.** *low*
- Evidence: "a || x, b* || y" and "B ... upper triangle matrix"; the code has
  a ∥ x, c* ∥ z and B lower triangular, as CONV-0004 says. `reciprocal_volume`
  asks "What about the pi factor?"; it is (2π)³/V.
- Fix: the docstrings follow CONV-0003 and CONV-0004.

## Symmetry

**A22. A symmetry that doesn't fit the lattice changes moments.** *high*, CLAUDE.md 6.6, CONV-0006.
- Place: `Crystal`, where the group meets the lattice.
- Evidence: a 4-fold axis along c in a cell of 4 × 5 × 6 Å is accepted, and a
  moment of 1 μ_B becomes 1.25 μ_B on two of the four atoms.
- Fix: check Wᵀ G W = G for the generators, with a tolerance from the config,
  and again if the lattice changes.

**A21. An anti-translation by a whole cell becomes time reversal.** *high*, CLAUDE.md 4.2, CONV-0006.
- Place: `mSymOp`, on construction.
- Evidence: the translation (1, 0, 0) with θ = −1 gives `x, y, z, -1`, which
  forbids every moment. It happens when a group is given in the parent cell.
- Fix: a message or an error. Time reversal given as such stays valid.

**A23. The reader of operations loses a term.** *high*, CLAUDE.md 4.2.
- Place: `mSymOp.from_string`.
- Evidence: `x+1/2+1/2, y, z, -1` is read as `x+1/2, y, z, -1`. Other unusual
  strings are refused without naming the cause: `x+1/12` gives a
  `SyntaxError`, `x+1` "Invalid literal for Fraction".
- Fix: read the whole expression or refuse it, naming the string. Test negative
  and whole-cell shifts, 1/12 and text left over at the end. Three fields given
  to a magnetic operation say that the time reversal is missing (ADR-0002).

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
- Fix, to be decided: warning or error. The advisor recommends an error that
  names the site, the operation and the difference.

**A25. Denominators above 6 are refused.** *medium*, ADR-0001.
- Evidence: inversion with the translation (1/12, 0, 0) gives a `ValueError`,
  and `x+1/8` isn't read. Magnetic cells need 8, 9 and 12.
- Fix: no limit. The limit also stops groups from growing without end today
  (0.3333 as a translation gives 10 000 operations), so a bound on the size of
  a group has to replace it.

**A34. Valid operations with an entry above 1 are refused.** *medium*, CONV-0006.
- Place: `mSymOp`, "matrix elements larger than 1".
- Evidence: the mirror normal to a, written in the cell (a, a+b, c) of an
  orthorhombic lattice, has the entry −2. It keeps the metric, so CONV-0006
  allows it. It gives a `ValueError`.
- The check also stops infinite groups: two mirrors, `-x, y, z` and
  `-x-y, y, z`, generate one, and are stopped by it.
- Fix: check for a finite group instead, before a large table is made.

**A13. Anti-translations are documented as not working, but work.** *low*
- Place: `MSG.from_xyz_strings` docstring, note 2.
- Evidence: two published groups come out right, see R-MSG below. The note may
  come from a group given in the parent cell (A21); that is a guess.
- Fix: correct the docstring; both groups become tests.

**A12. `symbol_HM` is incomplete.** *low*
- Evidence: `?` for the 3-fold `-y, x-y, z, +1`.
- Fix: complete it or say what it covers.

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
- Fix: compare the candidates on the test list of ADR-0001. Exact values must be
  readable from outside too; today `Atom.r` and `translation` return floats.

**A15. Inverses and moved positions are exact only by rounding.** *low*, CLAUDE.md 6.7.
- Place: `mSymOp.transform_position`, `mSymOp.inv`.
- Evidence: both go through floats and round back. `inv` is right for all 6960
  integer matrices with entries −1, 0, 1 and det ±1.
- Fix: ADR-0001.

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

**A37. The six accepted CONVs have no tests.** *medium*, CLAUDE.md 7.6.
- The lattice has none at all: `tests/test_lattice.py` is a stub.
- Each test names its CONV. What each has to tell apart:

  | CONV | Case |
  |---|---|
  | 0001 | a basis that isn't symmetric, so a transpose shows |
  | 0002 | a known angle, in degrees |
  | 0003 | the reciprocal volume (2π)³/V and the phase Q·r |
  | 0004 | A and B each, in a triclinic cell; UB can't show the frame |
  | 0005 | R-UB, with the signs of all components |
  | 0006 | a moment in a hexagonal cell; (1, 0, 0) → (−1, 1, 0) under the 3-fold |

- Where the code doesn't follow, a strict `xfail` (A9, A10).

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
- `README.md`: the quick start could give its result (4 Cu sites) and warn about
  A9 and A10 until they are fixed; the tested versions are `OPEN:`.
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
show A9.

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
this package. Checked here at `287e639`:

| Need | State |
|---|---|
| N1 a lattice from lengths in Å and angles in degrees, any crystal system | yes, tried cubic to triclinic; bad input A18 |
| N2 \|Q\| in Å⁻¹ for arrays of any (h, k, l) | yes |
| N3 UB from two reflections, not perpendicular, any lattice | **no**, A9 |
| N4 components of (h, k, l) through UB | wrong through A9; name A26 |
| N5 arrays: last axis (h, k, l), any axes before it; one point gives one value | yes, for (2, 4, 3) and (3,) |
| N6 UB never old after a change | **no**, A19 |
| N7 clear errors, never a silent `nan` | **no**, A18 |
| N8 light import, numpy ≥ 1.21.3, GPL-2.0-only | **no**, A20, A31 |

It keeps the lab frame, the angles of the instrument, the resolution, and the
mosaic, size and shape of the sample. Later it needs the way back from Q_sample
to (h, k, l). Open there: who owns the table of d-spacings of monochromator
crystals, this package, `qespace_neutrondata` or the instrument. Its own tests are the last check once
it uses this package.

## Closed

- **R1.** Commit `7b53cba` isn't green on its own (214 passed, 1 failed); the fix
  is in the next one, `17c1446`. Can't be fixed without rewriting history. A plan
  lists a commit's test changes with the commit that needs them.
- **A7.** Conventions were recorded in `ARCHITECTURE.md`. Now CONV-0001 to
  CONV-0006, merged in `287e639`.
