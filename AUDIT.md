# Audit

Findings that are open, from the advisor's reviews. Each has an ID (never
reused), a severity, the place, the rule it rests on, the evidence and a
proposed fix. The maintainer decides what is fixed, and when; a fixed finding
is moved to *Closed* with the commit that fixed it.

Severities: **rule broken** (a written rule: CLAUDE.md, an ADR or a CONV),
**docs gap** (the docs disagree with the code or are silent), **suggestion**
(no written rule is broken).

Evidence for R1 to R5 and A1 to A7 was taken on `main` at `dfae0d7` (merge of
`chore/trim-leftovers`), 2026-12-11; later findings name their commit. All with
`uv run --locked` (Python 3.10, numpy 2.2.6).

## Open

### From the review of `chore/trim-leftovers`

**R1. Commit `7b53cba` is not green on its own.** *rule broken*, CLAUDE.md 1.3.3.
- Evidence: `uv run pytest` at `7b53cba`: 214 passed, 1 failed
  (`tests/test_init.py::test_core_import_without_graphics`), 1 skipped. The fix
  is in the next commit, `17c1446`, because the plan put it there.
- Fix: none possible without rewriting history. Kept as a record; a plan
  lists a commit's test changes with the commit that needs them.

**R2. The graphics hint names an extra that does not exist.** *docs gap*.
- Place: `qespace_crystallography.utils.graphics.GRAPHICS_HINT`.
- Evidence: it tells users to depend on `qespace_crystallography[graphics]`;
  `pyproject.toml` has no `graphics` extra (removed in `0e647f3`).
  `tests/markers.py` also labels its skips with the `graphics` group.
- Fix: decide whether this package has graphics at all (CLAUDE.md 3.3.1). If
  not, remove `utils/graphics.py` and the graphics markers; if yes, add the
  extra back.

**R3. `DEV.md` lost procedures that were not specific to spinwaves.** *docs gap*.
- Evidence: `b673c89` removed the procedure for relaxing or raising a
  dependency floor and shortened the release procedure.
- Fix: decide with the planned retirement of `DEV.md`.

**R4. Unused imports left by the trim.** *suggestion*.
- Place: `Union` in `qespace_crystallography/crystal.py`; `numpy`, `pytest`,
  `Crystal`, `MSG`, `Atom` in `tests/conftest.py`.
- Fix: remove them.

**R5. An unconditional skip stands for a missing test.** *suggestion*,
CLAUDE.md 7.4 by analogy.
- Place: `tests/symmetry/test_magnetic_symmetry.py:92`, `skip("Not implemented yet")`.
- Fix: write the test, or record it as a strict `xfail` with the reason.

### From the check of `ARCHITECTURE.md` against the code

**A1. Magnetic atoms are not first in `Crystal.atoms_all`.** *docs gap*.
- Place: `ARCHITECTURE.md`, "Key conventions" ("Magnetic atoms first in all
  lists"), and the `Crystal` docstring (item 2).
- Evidence: P-1 (`-x, -y, -z, +1`), cubic 4 Å, O at (0.3, 0.2, 0.4), Fe at
  (0.1, 0.15, 0.2) with m = (0, 0, 1): `atoms_all` is
  `Fe_0, O_1, O_2, Fe_3`. `Crystal` sorts all atoms by coordinates;
  `atoms_magnetic` is filtered from that list afterwards.
- Fix: the maintainer decides whether magnetic atoms come first (then the code
  is wrong and gets a test) or not (then the docs describe the coordinate
  sort). The ordering is a design choice, for an ADR.

**A2. "`r` stored as `Fraction` array" is half true.** *docs gap*.
- Evidence: `Atom` stores `r` as a tuple of `Fraction`, reduced `% 1`; the
  public `Atom.r` returns a `float64` array.
- Fix: say both in `ARCHITECTURE.md` and in the `Atom` docstring.

**A3. "Active refactoring notes" in `ARCHITECTURE.md` are stale.** *docs gap*.
- Evidence: `SymOp`, `mSymOp` and `cSymOp` all name the method `to_string`;
  only four docstrings still refer to `to_str()` (`group.py`,
  `magnetic_symmetry.py` twice, `crystall_space_group.py`). `MSG` is
  `Group[mSymOp]` and adds only `from_xyz_strings`, `get_point_symmetry` and
  `get_orbit`; it has no generation algorithm of its own.
- Fix: drop the two stale notes; correct the four docstrings.

**A4. `SG` is not parametrised.** *docs gap*.
- Evidence: `ARCHITECTURE.md` shows `SG = Group[cSymOp]`; the code is
  `class SG(Group)`.
- Fix: parametrise the class, or describe it as it is.

**A5. `data_tables/` holds files no code reads.** *docs gap*.
- Evidence: `icons.mat` (MATLAB, not text) and `symmetry.dat` are read
  nowhere in `qespace_crystallography/` or `tests/`; `ARCHITECTURE.md` calls
  the folder "Raw database text files", and its scope note does not list
  these two.
- Fix: decide whether they go, with the other tables that leave the package
  (CLAUDE.md 3.4).

**A6. The test tree in `ARCHITECTURE.md` is incomplete.** *docs gap*.
- Evidence: it omits `tests/databases/__init__.py` and
  `tests/utils/__init__.py`.
- Fix: list them, or remove all `__init__.py` from `tests/` (CLAUDE.md 7.1).

**A7. Conventions are recorded in `ARCHITECTURE.md`, not as CONVs.** *rule broken*,
CLAUDE.md "Before planning" and 4.1, 8.
- Evidence: "Key conventions" in `ARCHITECTURE.md` states the 2π in the
  reciprocal basis, uvw positions and xyz moments, the sign of time reversal
  and the reduction of translations. `decisions/conventions/` does not exist.
- Done on `docs/conventions`: six draft CONVs, and `ARCHITECTURE.md` points to
  them. Closed when the maintainer accepts them and the branch is merged.

### From drafting the conventions (`docs/conventions`)

**A8. The lattice docstrings state a frame the code does not use.** *docs gap*.
- Place: docstrings of `Lattice` and `LatticeOriented` ("a || x, b* || y";
  "`B` ... Upper triangle matrix"), and `Lattice.reciprocal_volume` ("What
  about the pi factor?").
- Evidence: triclinic cell (3.1, 4.7, 5.3 Å; 81°, 97°, 113°) at `e548372`:
  a ∥ +x and b in the xy plane, b* is not along y, c* is along +z; `B` is
  lower triangular. The reciprocal volume is (2π)³/V = 3.5410 Å⁻³.
- Fix: the docstrings follow CONV-0004 and CONV-0003 once they are accepted.
  The frame is settled (maintainer, 2026-12-14).

**A9. `LatticeOriented` with two reflections does not put the second in the xy plane.** *rule broken* once
CONV-0005 is accepted; a bug.
- Place: `LatticeOriented(lattice_pars, orientation=(hkl1, hkl2))`, documented
  as "hkl1 is put along the `x` axis and hkl2 in the `xy` plane".
- Evidence: hkl1 = (1, 1, 0), hkl2 = (0, 1, 2): UB·hkl1 lies along +x, but the
  z component of UB·hkl2 is 0.41 Å⁻¹ (cubic, a = 4 Å), 0.27 (3, 4, 5 Å
  orthorhombic), 0.69 (4, 4, 6 Å, γ = 120°), 0.40 (the triclinic cell).
  U is a proper rotation in all four.
- Evidence at `cf29922`, against reference numbers from `qespace_instrument`
  (4, 5, 7 Å; 85°, 100°, 115°; o₁ = (1, 1, 0), o₂ = (−1, 2, 1)): the rule
  reproduces them within 5·10⁻⁷ Å⁻¹, the rounding of the numbers; the package
  is off by up to 0.0098 Å⁻¹. For 1963 random pairs in this cell, UB differs
  from the rule in 1958, and o₂ lands at y < 0 in 621.
- Cause: `constructU` takes the angle between the second vector and its
  projection on the xy plane as the angle of the rotation about x. That is
  the right angle only when the second vector is perpendicular to the first.
- Fix: the rule of CONV-0005, tested on an oblique lattice with the reference
  numbers above; until the code follows, a strict `xfail`.

**A10. Angles are returned in radians.** *docs gap* now; *rule broken* once
CONV-0002 is accepted.
- Place: `Lattice.get_tth`, `Lattice.scattering_angle` (deprecated),
  `Lattice.get_angle_between_planes`.
- Evidence: triclinic cell at `e548372`, (h, k, l) = (1, 2, −1), λ = 1.5 Å:
  `get_tth` returns 1.13423, which is 2θ = 64.986° in radians. Angles between
  planes are documented as radians (not measured). The maintainer's draft
  CONV-0002 puts every angle in degrees.
- Fix: after CONV-0002 is accepted, return degrees; a breaking change
  (CLAUDE.md 9.2).

**A11. The vector transforms of `mSymOp` do not say in which components the vector is.** *docs gap*.
- Place: `mSymOp.transform_axial_vec`, `mSymOp.transform_polar_vec`, and the
  `Atom` docstring (m in "cartesian (xyz) coordinates").
- Evidence: at `e548372`, `mSymOp.from_string('-y, x-y, z, +1')` maps the
  axial vector (1, 2, 3) to (−2, −1, 3), which is W applied to components
  along a, b, c. `Crystal` with the same 3-fold in a hexagonal cell (5, 5,
  7 Å; 90°, 90°, 120°) maps the Cartesian moment (1, 0, 0) to
  (−0.5, 0.866, 0), the Cartesian rotation. Both are right for their own
  components; a user who passes a Cartesian moment to the operation itself
  gets a wrong result in a non-orthogonal lattice.
- Fix: follow CONV-0006 and the names of ADR-0002 once accepted.

**A12. `mSymOp.symbol_HM` is incomplete.** *docs gap*.
- Evidence: at `e548372` it returns `?` for the 3-fold `-y, x-y, z, +1`.
- Fix: complete it or document what it covers.

**A13. Magnetic groups with time-reversal translations are documented as not working.** *docs gap*.
- Place: `MSG.from_xyz_strings` docstring, note 2: "MSGs with time reversal
  translations do not seem to work as expected".
- Evidence: they work in the cases tried. GdMn₂O₅ and NiO of Perez-Mato et al.
  (2015) give 8 and 128 operations, 24 and 32 magnetic sites and the right
  moments (run by the QESPACE advisor at `ba66db5`, `QESPACE2CRYST.md` §5; the
  counts found independently in `AUDIT_GPT.md` F3). At `55d29a6`,
  {1′ | ½, 0, 0} alone gives two sites with opposite moments.
- A guess at the cause of the note: a group given in the parent cell (A21).
- Fix: correct the docstring; both groups become tests. Row 7 of Table 3 in the
  paper is misprinted, see `QESPACE2CRYST.md` §5, so the test names its source
  and the correction.

**A14. Input positions are rounded silently.** *rule broken*, CLAUDE.md 4.2.
- Place: `Atom`, its position on construction and on assignment.
- Evidence: at `e548372`, `Atom(label='Fe', r=(0.1234, 1/3, 0.98765))`
  stores 106/859, 1/3, 80/81 (errors −7.0·10⁻⁷, 0, 4.3·10⁻⁶): each
  coordinate becomes the nearest rational with denominator ≤ 1000. Nothing
  is logged or documented in the class.
- It can change the structure. At `55d29a6` an atom at (0.0004, 0, 0) beside an
  inversion centre gives one atom at the origin instead of two.
- Fix: decided by ADR-0001.

**A15. Positions under symmetry and inverse operations are exact only by rounding.** *docs gap*, CLAUDE.md 6.7.
- Place: `mSymOp.transform_position`, `mSymOp.inv`, and the symmetrisation of
  atoms in `Crystal`.
- Evidence: at `e548372`, `transform_position` on a position held as
  rationals returns floats (it applies the float translation), and the atom
  rounds the result back (A14). `inv()` inverts W in floating point and
  rounds the translation to denominator ≤ 6.
- Checked: `inv()` inverts W through floats and truncates. For all 6960
  integer matrices with entries −1, 0, 1 and det ±1 this gives the right
  matrix, so no wrong result is known.
- Fix: decided by ADR-0001.

### From the maintainer's review of the conventions (2026-12-14)

**A16. ADR-0001 has no rule yet for reading a decimal position.** *docs gap*.
- Place: ADR-0001, `OPEN:`. The ADR is a cornerstone of the package
  (maintainer), so it is tested thoroughly before it is accepted.
- Evidence: exactly as written, a float 1/3 becomes 3333333333333333/10¹⁶.
  With a denominator ≤ 1000, 0.1234 becomes 106/859. Read exactly,
  (0.3333, 0.6667, 0) on a 3-fold axis gives 3 sites instead of 1.
- Not a fix: a higher denominator limit only moves the failure (maintainer).
- Fix: compare the candidate rules on the test list of ADR-0001 when it is
  implemented.

**A17. The sign of the spin against the moment is fixed by a default.** *docs gap*.
- Place: `Atom`, `s` and `g_tensor`.
- The maintainer's intent: S is a magnitude without sign, so that this
  package needs no convention for m = −g μ_B S, which another package holds.
- Evidence: this is not enough as the code stands. `s` accepts −2.5. The
  default g-tensor is −2 and its docstring gives the Zeeman term as
  μ_B S g H. With a positive g the relation m = −g μ_B S gives +g μ_B S·H, so
  the negative default amounts to a spin along the moment, not opposite.
- Fix: refuse a negative S, and take the g-tensor out of this package (it
  belongs to the package that holds the convention) or drop its default.

**A18. Impossible input to the lattice gives a plausible or empty result.** *rule broken*, CLAUDE.md 6.6.
- Place: `Lattice`, `LatticeOriented`.
- Evidence at `cf29922`:
  - angles (60°, 60°, 170°) are accepted; the volume is `nan`;
  - parallel reflections (1, 1, 0), (2, 2, 0) give a UB without an error, and
    so does o₁ = (0, 0, 0).
- Fix: a clear error for each.

**A19. UB keeps its old value when the lattice parameters are changed in place.** *suggestion*.
- Evidence at `cf29922`: for a = 4 Å, after `lattice_parameters[0] = 8` the
  lattice reports a = 8 Å and UB₁₁ stays 1.571 Å⁻¹ instead of 0.785.
- Fix: parameters that can't be changed in place, or UB calculated from them.

**A20. The licence and the numpy floor don't fit `qespace_instrument`.** *suggestion*.
- Evidence: its report (2026-12-14) asks for a licence compatible with
  GPL-2.0-only and for numpy ≥ 1.21.3. This package is GPL-3.0-or-later, which
  isn't compatible with GPL-2.0-only, and needs numpy ≥ 1.23.3.
- It decides whether `qespace_instrument` can import this package at all, so it
  comes before the work on the lattice is offered to it.
- Fix: the maintainer's decision, for both packages together.

### From the reviews of 2026-12-14 (`AUDIT_GPT.md`, `QESPACE2CRYST.md`)

Run again by the advisor at `55d29a6`, through the public API.

**A21. An anti-translation by a whole cell silently becomes time reversal.** *rule broken*, CLAUDE.md 4.2.
- Place: `mSymOp`, on construction.
- Evidence: the translation (1, 0, 0) with θ = −1 gives `x, y, z, -1`. That
  operation forbids every moment; the one given reverses it in the next cell.
- Fix: CONV-0006 doesn't allow such a cell. Say so when it happens: a message
  or an error. Time reversal given as such stays valid.

**A22. A symmetry that doesn't fit the lattice is accepted.** *rule broken*, CLAUDE.md 6.6.
- Place: `Crystal`, where the group meets the lattice.
- Evidence: a 4-fold axis along c in a cell of 4 × 5 × 6 Å gives 4 atoms, and a
  moment of 1 μ_B becomes 1.25 μ_B on two of them. No message.
- Fix: check Wᵀ G W = G (CONV-0006) for the generators, with a tolerance from
  the config, and again if the lattice changes.

**A23. The triplet parser loses a term.** *rule broken*, CLAUDE.md 4.2.
- Place: `mSymOp.from_string`.
- Evidence: `x+1/2+1/2, y, z, -1` is read as `x+1/2, y, z, -1`. Other unusual
  triplets are refused, but the error doesn't name the cause: `x+1/12` gives a
  `SyntaxError`, `x+1` "Invalid literal for Fraction".
- Fix: read the whole expression or refuse it, naming the triplet.

**A24. A moment that the site doesn't allow is kept, with a warning.** *suggestion*.
- Place: `Group.symmetrize`, used by `Crystal`.
- Evidence: an atom on a mirror plane normal to z with the moment (1, 0, 1) μ_B
  and θ = +1 keeps it, where the group allows only (0, 0, m). The warning shows
  both. The result didn't depend on the order of the generators in the one case
  tried.
- Fix: the maintainer decides between a warning and an error. An error is the
  advisor's recommendation, since the result is a structure without the stated
  symmetry.

**A25. Operations with a denominator above 6 are refused.** *suggestion*.
- Evidence: inversion with the translation (1/12, 0, 0) gives a `ValueError`,
  and `x+1/8` isn't parsed. Magnetic cells need 8, 9 and 12.
- Fix: ADR-0001, no limit.

What became of the points of `AUDIT_GPT.md`:

| Point | Where it went |
|---|---|
| F1, F2, F3 | CONV-0006; A13, A21, A22, A24 |
| F4, F5 | ADR-0001; A14, A16, A23, A25 |
| F6 | CONV-0003 to CONV-0005 |
| F7 | evidence for A9; the reference numbers for its test |
| F8 | A18, A19, A20; the checks of the lattice task in `PLAN.md` |
| F9 | ADR-0002; A11, A17 |
| F10 | open: how changed numbers and renames are released (`PLAN.md`) |
| F11 | `ARCHITECTURE.md`, this file; the rest open: the diagram `pkg_structure.drawio` still shows SpinW parts, `DEV.md` (R3) |
| F12 | the order of work in `PLAN.md` |

Not taken over: that `in1d` is only deprecated in numpy 2, since CLAUDE.md 6.9
avoids it either way.

### From the inventory for ADR-0002 (`examples/adr_0002_names.md`)

Run at `9c8de02`, through the public API.

**A26. `xyz` is the crystal frame in `Lattice` and the sample frame in `LatticeOriented`.** *docs gap*.
- Place: `hkl2xyz`, `uvw2xyz`, `xyz2hkl`, `xyz2uvw`, replaced in `LatticeOriented`.
- Evidence: cubic, a = 4 Å, o₁ = (0, 1, 0), o₂ = (1, 0, 0): (0, 1, 0) gives
  (0, 1.571, 0) Å⁻¹ in `Lattice` and (1.571, 0, 0) in `LatticeOriented`. The
  docstrings are the same.
- Fix: ADR-0002: `_xyz` is always the crystal frame, the sample frame gets its
  own conversions.

**A27. `is_in_scattering_plane` accepts every point below the plane.** *rule broken*, CLAUDE.md 6.8; a bug.
- Evidence: cubic, a = 4 Å, o₁ = (1, 0, 0), o₂ = (0, 1, 0): (0, 0, 1) gives
  `False`, (0, 0, −1) with z = −1.571 Å⁻¹ gives `True`. It tests z < 10⁻⁷, not
  |z|, with a fixed threshold.
- Fix: test |z| relative to |Q|, with a tolerance from the config; or leave the
  test to the instrument package, which asks to own it.

**A28. The bond list cuts `d_uvw` to integers.** *rule broken*, CLAUDE.md 4.2; a bug.
- Place: `Crystal.get_atomic_distances`, field `d_uvw`.
- Evidence: atoms at (0, 0, 0) and (½, ½, ½), cubic, a = 4 Å: `d_xyz` is
  (2, 2, 2) Å, `d_uvw` is (0, 0, 0) instead of (½, ½, ½).
- Fix: store `d_uvw` with fractions; only `n_uvw` is an integer triplet.

**A29. The bond list misses bonds in an oblique cell.** a bug.
- Evidence: cell 4, 5, 7 Å; 85°, 100°, 115°; atoms at (0.1, 0.2, 0.3) and
  (0.6, 0.7, 0.9), dmax = 8 Å: 63 entries, a direct count over ±6 cells gives
  66. In two cubic cells the numbers agree (110, 18).
- Likely cause: the range of cells comes from dmax/a, dmax/b, dmax/c, not from
  the spacing of the planes, and it is one cell shorter on the positive side.
- Fix: the range from the plane spacings, with a direct count as the test.

**A30. No name says which cell fractional components belong to.** *suggestion*, parked.
- Place: ADR-0002, gap G4 of `examples/adr_0002_names.md`.
- Evidence: (½, 0, 0) of a parent cell and (1, 0, 0) of a cell doubled along a
  are the same Q, and both would be called `Q_hkl`. The package has no
  conversion between cells yet, so nothing is ambiguous today.
- Reconsider when related cells are implemented (maintainer, 2026-12-14). The
  advisor's proposal then: the cell as a word in front, `parent_Q_hkl`.

### Known, not yet reviewed in detail

- Logging is configured at import (`qespace_crystallography/__init__.py`,
  `logging.config.dictConfig`), against CLAUDE.md 3.3.2.
- `__init__.py` files in `tests/`, against CLAUDE.md 7.1.
- Out of scope (CLAUDE.md 3.4): `utils/functions.py`, `utils/physics.py`,
  `utils/arrays.make_exc_dtype`, the LSWT-oriented parts of `utils/linalg.py`
  (`rot_Rn`, the only use of a propagation vector, has no caller here),
  the ion, isotope, colour and X-ray tables.
- Not verified in `ARCHITECTURE.md`: `__mul__` and `inv()` use
  `self.__class__`; the silent-correction / raise behaviour at the tolerance;
  "no `np.allclose` uses `geometric` yet". `DEV.md` was not checked.

## Closed

None yet.
