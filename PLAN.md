# Plan

1. [x] Borrow CLAUDE.md from established projects.
2. [x] Clean up pyproject.toml
3. [x] Crawl over the package and finalize cleanup (`chore/trim-leftovers`,
   merged in `dfae0d7`). Open findings in `AUDIT.md`.
4. [x] Record the conventions as CONVs (accepted 2026-12-14). ADR-0001 and
   ADR-0002 stay drafts until they are implemented.
5. [ ] Fix the `AUDIT.md` findings, in this order (each step gets its own *Now*,
   branch and OK):
   1. [ ] lattice and orientation: A8, A9, A10, A18, A19, A26, A27, A32 and the
      tests of CONV-0001 to CONV-0005 (A37). **Now**, below;
   2. [ ] an import without effects: A31;
   3. [ ] symmetry: A12, A13, A21 to A25, A34, the test of CONV-0006 (A37), then
      ADR-0001 with its tests (A14 to A16);
   4. [ ] names, atoms and bonds: the rest of ADR-0002, A1, A11, A17, A28, A29,
      A33;
   5. [ ] documentation and clean-up: the rest.

   Beside these, for the maintainer: the licence and the numpy floor with
   `qespace_instrument` (A20), and how changes are released (A35).

## Now: lattice and orientation

**Goal.** A lattice and a mounted crystal give right numbers, can't go stale, and
refuse bad input. Afterwards N1 to N7 of `AUDIT.md`, "What `qespace_instrument`
needs", hold.

**Who.** An implementer (CLAUDE.md 11.2), in its own worktree. It starts on
the maintainer's word, once this plan is committed on `main`.

**Branch:** `feat/fixed-lattice`.

**Rests on:** CONV-0001 to CONV-0005 (accepted); ADR-0003 and the lattice part of
ADR-0002, both drafts that this step tries out. The implementer reports what
didn't work in them; the advisor corrects them.

### Decided (maintainer, 2026-12-14)

- Nothing is released yet, so names and units change without deprecated aliases.
- `lattice_type` goes (A32). `is_in_scattering_plane` stays and is repaired (A27):
  |z| of Q_sample relative to |Q|, against `config.tolerances.geometric`, which
  is there for directions given by the user. Q = 0 is in the plane.
- The orientation from one reflection goes, since one reflection doesn't fix U
  (CONV-0005). Two reflections, or U itself, stay.
- `abc` and `abg` become `lengths` and `angles`, `abg_rad` goes, so that `abc`
  means only the suffix of ADR-0002.

### How it should read

Names to be judged on use, not fixed by this plan:

```python
lattice = Lattice((4, 5, 7, 85, 100, 115))          # Å, degrees
warmer = lattice.replace(a=4.02)                    # a copy, lattice stays
m_xyz = lattice.abc2xyz((1, 1, 0))                  # a published moment

mounted = LatticeOriented((4, 5, 7, 85, 100, 115),
                          orientation=((1, 1, 0), (-1, 2, 1)))
mounted.hkl2xyz((1, 0, 0))                          # crystal frame, as in lattice
mounted.hkl2sample((1, 0, 0))                       # UB (h, k, l)
mounted.is_in_scattering_plane((1, 0, 0))           # False
turned = mounted.replace(orientation=((0, 0, 1), (1, 1, 0)))
lattice.get_tth((1, 0, 0), wavelength=1.5)          # degrees
```

### Commits

Each one green on its own. A test that shows a known error comes first as a
strict `xfail` with its ID, and loses the mark in the commit that repairs it.

1. `test: cover the lattice and its conventions`: `tests/test_lattice.py`, from a
   stub. Tests naming CONV-0001 to CONV-0005; round trips; arrays. Strict `xfail`
   for A9, A10, A18, A19, A26, A27.
2. `feat!: fix a lattice once it is made`: A19, A18, ADR-0003. One check of the
   input, errors (`ValueError`) that name the cause.
3. `fix!: put the second reflection in the plane`: A9, the rule of CONV-0005; U
   given as a matrix must be a proper rotation; the orientation from one
   reflection goes.
4. `feat!: separate the crystal and the sample frame`: A26, A27, `abc2xyz`,
   `lengths` and `angles`; `lattice_type` goes.
5. `fix!: return angles in degrees`: A10; docstrings of both classes after the
   CONVs (A8).

Commits 2 to 5 carry a `BREAKING CHANGE:` footer saying what changed, with
numbers where results change (CLAUDE.md 9.2).

### Files

`qespace_crystallography/lattice.py`, `tests/test_lattice.py`;
`qespace_crystallography/crystal.py` only where it uses the lattice;
`qespace_crystallography/config.py` only the docstring of `geometric` ("Not used
yet" is no longer true);
`ARCHITECTURE.md` and `README.md` where they describe it. Nothing else, no
dependency. `AUDIT.md`, `PLAN.md` and `decisions/` stay with the advisor.

### Checks

Every case in a triclinic cell; a cubic one hides most errors.

| What | Against |
|---|---|
| UB, its signed components, angles | R-UB in `AUDIT.md`, 1·10⁻⁸ Å⁻¹ |
| \|Q\| | 2π/d, with 1/d² from the lattice parameters alone |
| A, B | directions of CONV-0004; Aᵀ B = 2π 1; det A > 0 |
| random pairs o₁, o₂, also perpendicular, along an axis, and o₁ along −x before turning | o₁ on +x; o₂ with z = 0, y > 0; det U = 1 |
| −o₁, −o₂ | UB turned by 180° about z |
| every conversion | its inverse; `hkl2xyz` of a mounted crystal equals that of the lattice, `hkl2sample` differs |
| `abc2xyz((1, 1, 0))` at γ = 115° | \|m\| = √(2 + 2 cos γ) = 1.075 |
| angles | 2θ = 64.986° for (1, 2, −1), λ = 1.5 Å, cell 3.1, 4.7, 5.3 Å; 81°, 97°, 113° |
| `is_in_scattering_plane` | R-UB: (1, 1, 0), (−1, 2, 1), (1, −2, −1) and 0 yes; (1, 0, 0) and (−1, 0, 0), z = ±0.296 Å⁻¹, no; the same for Q scaled by 10⁻³ and 10³ |
| arrays (3,), (5, 3), (3, 3), (2, 4, 3) | the same point by point; a wrong last axis fails |
| bad input: angles (60, 60, 170), 0, 180, negative, zero, `nan`, `inf`; o₁ ∥ o₂, o₁ = 0; U = diag(1, 1, −1) | `ValueError` naming the cause |
| every way to change a lattice: setter, `lattice_parameters`, returned matrices, the caller's list | fails or has no effect |
| the whole suite | 215 passed, 1 skipped before this step; none lost |

Also with numpy 1.23.3 and the newest numpy 2, each in an isolated environment
(`DEV.md`, "Compatibility checks"). Relative tolerances come from the config.

### Report

As in CLAUDE.md 1.3.5, with the numbers of the checks, and what in ADR-0002 and
ADR-0003 turned out wrong or missing.

## Standing decisions of the maintainer

Not recorded elsewhere; from writing the conventions (2026-12-11 to 14).

- Wording: "lattice parameters", never "lattice constants": they change with
  temperature and pressure.
- A CONV states the intended physics: no test, no numbers from runs, no state of
  the code. It cites no other CONV of this package unless it can't be stated
  without it.
- No CONV for space-group settings, BNS and OG: an ADR when group tables are
  added.
- No CONV for the propagation vector k and the sign of its phase: nothing here
  uses it. It belongs to the package for spin waves, unless this package comes to
  describe magnetic structures with k.
