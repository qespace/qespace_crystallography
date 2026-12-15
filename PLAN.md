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

**Who.** An implementer (CLAUDE.md 11.2), in its own worktree. Not started before
the questions below are answered and this plan is committed on `main`.

**Branch:** `feat/exact-positions`.

**Rests on:** CONV-0006 (accepted); ADR-0001, a draft that this step tries out and
completes, with its list of tests. Operations are exact already (`9995b89`).

### Open questions

These are the `OPEN:` item of ADR-0001.

| # | Question | Options | The advisor recommends |
|---|---|---|---|
| OPEN: Q1 | How does a decimal become a rational? | (a) As written: text and fractions exactly; a float by its shortest decimal, which is what was typed, so 0.33333 is 33333/100000. (b) The nearest fraction with a limited denominator, as now. | (a). It changes no value silently. (b) fails for any limit (ADR-0001). |
| OPEN: Q2 | Is a position close to a special position moved onto it? | (a) Never by itself: the crystal warns, naming the atom, the special position and the distance in Å, and the user gives the exact value. (b) Moved within a distance, with a warning. (c) Neither. | (a). With (a), Mn₃Sn printed as 0.33333 gives 4 Sn and a warning that they lie 2·10⁻⁵ Å from (1/3, 2/3); with (b), 2 Sn. |
| OPEN: Q3 | Up to which distance does Q2 look? | A length in Å in the config, measured with the metric of the lattice. | 10⁻³ Å. Then the 0.0004 beside an inversion centre (1.6·10⁻³ Å in a 4 Å cell) stays two atoms without a warning, and 0.33333 warns. |
| OPEN: Q4 | How are exact positions read back? | (a) `r_uvw` as fractions, the name of ADR-0002, with `r` kept as floats until the step of names. (b) `r` itself as fractions. | (a): exact where asked for, floats stay at hand. |

### Commits

Each one green on its own; known errors first as strict `xfail` with their ID.

1. `test: cover exact positions`: the tests of ADR-0001 that need no answer above,
   and R-SN, as `xfail` where the code fails.
2. `feat!: read positions exactly`: A14 and A16, by the rule of Q1; the limit of
   1000 on denominators goes; exact read-back (Q4, A2).
3. `feat!: move positions exactly`: A15; `transform_position`, the orbits and the
   atoms of a crystal in exact arithmetic for exact positions.
4. `feat: report positions near a special position`: Q2 and Q3.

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
| Mn₃Sn, R-SN in `AUDIT.md` | Sn at (1/3, 2/3, ¼) gives 2, at the printed (0.33333, 0.66667, ¼) 4 and the message of Q2 |
| exact moves | an operation on a rational position gives a rational; g g⁻¹ r = r exactly for NiO |
| multiplicities | general and special positions of P-1, P3, P4/mmm and the group of Mn₃Sn, derived by hand in the test, from fractions, text, floats and rounded decimals; orbit × site symmetry = order |
| published structures | GdMn₂O₅ and NiO as in the tests of the symmetry step, unchanged; their coordinates read back as given |
| a site close to a special position on purpose | stays where it is |
| time and memory | NiO and the 24 atoms of GdMn₂O₅, before and after |
| the whole suite | 623 passed, 1 skipped before this step; none lost |

The International Tables and the Bilbao server aren't in this repository: the
multiplicities are derived by hand, and the report says which groups that covers.
Also with numpy 1.23.3 and the newest numpy 2 (`DEV.md`, "Compatibility checks").

### Report

As in CLAUDE.md 1.3.5, with the numbers of the checks, and what in ADR-0001 turned
out wrong or missing, so that the advisor can complete it for acceptance.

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
