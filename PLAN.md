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
   3. [ ] exact positions: ADR-0001 with its tests (A14 to A16, A2). **Now**,
      below;
   4. [ ] names, atoms and bonds: the rest of ADR-0002, A1, A11, A17, A28, A29,
      A33;
   5. [ ] an import without effects (A31), leftovers in the lattice (A44),
      documentation and clean-up: the rest.

   Beside these, for the maintainer: the licence and the numpy floor with
   `qespace_instrument` (A20), and how changes are released (A35).

## Now: exact positions

**Goal.** A position keeps the value it is given, moves exactly under symmetry, and
is never changed without a message. Afterwards ADR-0001 can be accepted.

**Who.** An implementer (CLAUDE.md 11.2), in its own worktree. It starts on the
maintainer's word, once this plan is committed on `main`.

**Branch:** `feat/exact-positions`.

**Rests on:** CONV-0006 (accepted); ADR-0001, a draft that this step tries out and
completes, with its list of tests. Operations are exact already (`9995b89`).

### Decided (maintainer, 2026-12-15)

These settle the `OPEN:` item of ADR-0001.

- **Reading:** a position is kept as written: text and fractions exactly, a float by
  its shortest decimal, so 0.33333 is 33333/100000. The limit on denominators goes.
  Changed after commit 5 (maintainer, 2026-12-15): a float that is bit for bit the
  float of p/q, with q up to `config.tolerances.max_denominator` (default 48), is read
  as p/q, so the float 1/3 is 1/3; 0 turns this off. Printed decimals, such as
  0.33333, and floats close only by arithmetic, such as 1 - 2/3, stay as written.
- **Special positions:** a position is never moved by itself. If it lies within a
  distance of a special position, the crystal warns, naming the atom, the special
  position and the distance in Å, measured with the metric. The distance is a
  variable in `config`, default 10⁻³ Å.
- **Atoms too close:** a position near a special one usually puts two atoms close to
  each other, so the crystal also checks the distances between its atoms, with
  periodic images, and warns for a pair closer than a minimum distance, naming both
  atoms and the distance. That distance is a variable in `config` too.
- **Read-back:** `r_uvw` returns the exact position as fractions (ADR-0002); `r`
  stays as floats until the step of names.
- **Precision only in `config`** (see "Standing decisions"): every precision and limit
  this step touches moves there, `AUDIT.md` A45.

- **Minimum distance between atoms:** default 0.5 Å (maintainer, 2026-12-15):
  shorter than any bond between atoms in a solid (the shortest, O–H, is about
  0.96 Å), and far longer than the pairs a misread special position makes, such as
  0.33333 for 1/3 in Mn₃Sn (6·10⁻⁵ Å apart, 3·10⁻⁵ Å from (1/3, 2/3, ¼)).

### Commits

Each one green on its own; known errors first as strict `xfail` with their ID.

1. `test: cover exact positions`: the tests of ADR-0001, R-SN, the warnings and
   A45, as `xfail` where the code fails.
2. `feat!: read positions exactly`: A14 and A16, by the rule above; the limit of
   1000 on denominators goes; exact read-back with `r_uvw` (A2).
3. `feat!: move positions exactly`: A15; `transform_position`, the orbits and the
   atoms of a crystal in exact arithmetic for exact positions.
4. `feat: warn about special positions and close atoms`: both distances in `config`.
5. `refactor: take every precision from config`: A45.
6. `feat: recognise floats of small fractions`: the change of the reading rule
   above, and two missing tests (close atoms through a farther periodic image, the
   moment threshold read from `config`).

Commits 2 and 3 carry a `BREAKING CHANGE:` footer, with the number of atoms that
changes and by how much positions move.

### Files

`qespace_crystallography/atom.py`, `crystal.py`, `config.py`, `symmetry/`;
`tests/test_atom.py`, `tests/test_crystal.py`, `tests/symmetry/`; `ARCHITECTURE.md`
and `README.md` where they describe it. Nothing else, no dependency. `AUDIT.md`,
`PLAN.md`, `CHANGELOG.md`, `decisions/` and `examples/` stay with the advisor.

### Checks

| What | Against |
|---|---|
| reading | 0.06975, 0.20590 and 0.0004 kept as given; the text "0.3333" and the fraction 1/3 kept; the float 1/3 by the rule of Q1 |
| 0.0004 beside an inversion centre | 2 atoms, as given |
| Mn₃Sn, R-SN in `AUDIT.md` | Sn at (1/3, 2/3, ¼) gives 2 atoms and no warning; at the printed (0.33333, 0.66667, ¼) 4, with both warnings, naming (1/3, 2/3, ¼) and the distances |
| exact moves | an operation on a rational position gives a rational; g g⁻¹ r = r exactly for NiO |
| multiplicities | general and special positions of P-1, P3, P4/mmm and the group of Mn₃Sn, derived by hand in the test, from fractions, text, floats and rounded decimals; orbit × site symmetry = order |
| published structures | GdMn₂O₅ and NiO as in the tests of the symmetry step, unchanged; their coordinates read back as given |
| a site close to a special position on purpose | stays where it is; warns only within the config distance; no warning once the distance in `config` is set below it |
| close atoms | a pair below the minimum distance warns once, with periodic images, in a triclinic cell too; changing the value in `config` changes the verdict at call time |
| `config` | every precision and limit of A45 read from `config` at call time; `override_tolerances` covers the new ones |
| time and memory | NiO and the 24 atoms of GdMn₂O₅, before and after |
| the whole suite | 623 passed, 1 skipped before this step; none lost |

The International Tables and the Bilbao server aren't in this repository: the
multiplicities are derived by hand, and the report says which groups that covers.
Also with numpy 1.23.3 and the newest numpy 2 (`DEV.md`, "Compatibility checks").

### Report

As in CLAUDE.md 1.3.5, with the numbers of the checks, and what in ADR-0001 turned
out wrong or missing, so that the advisor can complete it for acceptance.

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
