# Plan

1. [x] Borrow CLAUDE.md from established projects.
2. [x] Clean up pyproject.toml
3. [x] Crawl over the package and finalize cleanup (`chore/trim-leftovers`,
   merged in `dfae0d7`). Open findings in `AUDIT.md`.
4. [x] Record the conventions as CONVs (accepted 2026-12-14). ADR-0001 and
   ADR-0002 stay drafts until they are implemented.
5. [ ] Fix the `AUDIT.md` findings, in this order (each step gets its own *Now*,
   branch and OK):
   1. [x] lattice and orientation (`feat/fixed-lattice`, merged in `1e0b48e`);
   2. [x] symmetry (`feat/checked-symmetry`, merged in `9995b89`);
   3. [x] exact positions (`feat/exact-positions`, merged in `d8b0b54`);
   4. [ ] bonds: A28, A29. **Now**, below;
   5. [ ] names and atoms: the rest of ADR-0002, A1, A11, A17, A33, A46;
   6. [ ] an import without effects (A31), leftovers in the lattice (A44),
      documentation and clean-up: the rest.

   Beside these, for the maintainer: the licence and the numpy floor with
   `qespace_instrument` (A20), and how changes are released (A35).

## Now: bonds

**Goal.** The bond list of a crystal is complete in any cell and says exactly
which cell each neighbour is in. It is split from the names and atoms, which
need the maintainer's decisions first, because its two issues are high and need
none of them.

**Who.** An implementer (CLAUDE.md 11.2), in its own worktree. It starts on the
maintainer's word, once this plan is committed on `main`.

**Branch:** `fix/bond-list`.

**Rests on:** CONV-0001 to CONV-0004 (accepted); ADR-0001, a bond keeps the
integers of its cell beside the positions; ADR-0002 for the names `d_uvw`,
`d_xyz`, `n_uvw`. The standing decision on `config`.

### What is wrong (`AUDIT.md`, run again at `d8b0b54`)

- A28: `d_uvw` is stored as integers, so from (0, 0, 0) to (½, ½, ½) it is
  (0, 0, 0) while `d_xyz` is (2, 2, 2) Å.
- A29: cells are searched up to dmax/a, dmax/b, dmax/c, one fewer on the positive
  side. Cell 4, 5, 7 Å; 85°, 100°, 115°, atoms at (0.1, 0.2, 0.3) and
  (0.6, 0.7, 0.9), up to 8 Å: 61 bonds, 64 by a direct count over ±6 cells.
- Found with them: with the default `dmin = -1` each atom is listed as its own
  neighbour at 0 Å (2 entries above); distances are float32; the docstring
  names the fields `i`, `j`, the array has `id1`, `id2`.

### Decided

- **Q1, the result** (maintainer, 2026-12-15, in a side chat): a plain `dict` of
  numpy arrays, no structured array (slow to compute with) and no new class (one
  more thing to read about). Keys `distance` (N,) in Å, `d_xyz` (N, 3) in Å in
  the crystal frame, `d_uvw` (N, 3) floats, `i` and `j` (N,) integer indices into
  `atoms_all`, `n_uvw` (N, 3) integers; all in the same order, sorted by
  distance, with d_uvw = r_j + n_uvw − r_i. Each array is read-only; keys, units
  and shapes are documented in the docstring.
- **Q2, no self-pairs** (maintainer, 2026-12-15): an atom is never its own
  neighbour in the same cell; only distances above 0 are listed, whatever `dmin`
  is.

### Commits

Each one green on its own; known errors first as strict `xfail` with their ID.

1. `test: cover the bond list`: a direct count over enough cells in triclinic
   and cubic cells; d_uvw = r_j + n_uvw − r_i; d_xyz = A d_uvw; distances in
   float64; no zero distance; the keys, shapes and read-only arrays of Q1; as
   `xfail` where the code fails.
2. `fix!: list every bond with its exact cell`: A28, A29, and the findings
   above. The range of cells comes from the metric, as in the check of close
   atoms; if both need it, one private helper serves both.

Commit 2 carries a `BREAKING CHANGE:` footer: a dict instead of a structured
array, `d_uvw` as floats, no self-pairs, and how many bonds the oblique case gains.

### Files

`qespace_crystallography/crystal.py`, `tests/test_crystal.py`, and
`ARCHITECTURE.md` and `README.md` where they describe it. Nothing else, no
dependency. `AUDIT.md`, `PLAN.md`, `CHANGELOG.md`, `decisions/` and `examples/`
stay with the advisor.

### Checks

| What | Against |
|---|---|
| completeness | a direct count over cells far enough out, in at least three triclinic cells, among them γ = 8°, and two cubic cells; the oblique case above gives 64 |
| exact cell | for every bond, r_j + n_uvw − r_i = d_uvw and A d_uvw = d_xyz |
| A28 | (0, 0, 0) to (½, ½, ½), cubic 4 Å: d_uvw (½, ½, ½), d_xyz (2, 2, 2) Å, n_uvw (0, 0, 0) |
| limits | `dmin` and `dmax` bounds as documented, a bond at exactly dmax |
| symmetry | in a crystal with symmetry, bonds of equivalent atoms have the same lengths |
| time | GdMn₂O₅ with O (64 atoms) up to 8 Å, before and after |
| the whole suite | 729 passed, 1 skipped before; none lost; numpy 1.23.3 and the newest numpy 2 |

### Report

As in CLAUDE.md 1.3.5, with the numbers of the checks.

## Next: names and atoms

Answered by the maintainer (2026-12-15). The step is planned only after the
discussion of how the constructors of `Atom` and `Crystal` look (Q7).

- **Q3, A1, the order of `atoms_all`:** "both magnetic and non-magnetic". The
  advisor reads it as: `atoms_all` holds magnetic and non-magnetic atoms alike,
  in the order by position, and the docstring that puts magnetic atoms first is
  what changes. OPEN: to be confirmed.
- **Q4, A33, what makes an atom magnetic:** a spin or a magnetic moment, either
  one; an atom may be given with zero moment, zero spin or both. Today both are
  needed. This may change again when the constructor of `Atom` is reworked.
- **Q5, A17, the g-tensor and anisotropy matrix:** meant as a rank-2 tensor an
  atom may hold, such as a displacement ellipsoid or a g-tensor, so that a plot
  shows an ellipsoid with a physical meaning instead of a sphere. Parked: no
  work on these fields until it is taken up (`AUDIT.md` A17).
- **Q6, A46:** `transform_position` always returns exact positions, reading
  floats by the rule of `Atom`.
- **Q7, ADR-0002:** `Atom.r` stays for now. Removing it, and `m` becoming
  `m_xyz`, wait for a discussion of how the constructors of `Atom` and `Crystal`
  look.

## Standing decisions of the maintainer

Not recorded elsewhere; from writing the conventions (2026-12-11 to 14) and later.

- **No precision is hard-coded.** Every tolerance, threshold distance and size
  limit lives in `config` as a named variable, read at call time, so a user can set
  it to their needs. That is why the config module exists (2026-12-15). Plans and
  reviews check for numbers used as a precision anywhere else, and for `np.allclose`
  or `np.isclose` with numpy's default tolerances.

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
