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
   2. [ ] symmetry: A12, A13, A21 to A23, A25, A34, A39 to A43 and the test of
      CONV-0006 (A37). **Now**, below;
   3. [ ] exact positions: ADR-0001 with its tests (A14 to A16);
   4. [ ] names, atoms and bonds: the rest of ADR-0002, A1, A11, A17, A28, A29,
      A33;
   5. [ ] an import without effects (A31), leftovers in the lattice (A44),
      documentation and clean-up: the rest.

   Beside these, for the maintainer: the licence and the numpy floor with
   `qespace_instrument` (A20), and how changes are released (A35).

## Now: symmetry

**Goal.** Operations are read as they are written, groups are finite and right, and
a crystal accepts only a symmetry that fits its lattice. Nothing wrong passes
silently.

**Who.** An implementer (CLAUDE.md 11.2), in its own worktree. It starts on the
maintainer's word, once this plan is committed on `main`.

**Branch:** `feat/checked-symmetry`.

**Rests on:** CONV-0006 (accepted); the parts of ADR-0001 about operations (exact,
no limit on denominators, finite groups) and the text form of ADR-0002, both
drafts. How a position is stored and read (A14 to A16) stays for the next step.

### Decided (maintainer, 2026-12-15)

- A lattice that the symmetry doesn't fit is an error (A22), beyond
  `tolerances.geometric`, relative. The user then makes the parameters equal, or
  chooses the lower symmetry.
- A moment that the symmetry of its site forbids stays a warning (A24), to be
  reconsidered later. This step leaves it as it is.
- `symbol_HM` (A12) and the property `str` of an operation (ADR-0002) go.

### How it should read

```python
group = MSG.from_strings(["1/2+x, 1/2-y, -z, +1", "x+1/2, y, z, -1"])
mSymOp.from_string("x+1/12, y, z, +1").to_string()   # 'x+1/12, y, z, +1'
mSymOp.from_string("x+1, y, z, -1")     # ValueError: a whole cell with time reversal ...
group.get_point_symmetry((0.5, 0, 0))   # right on cell boundaries too
```

### Commits

Each one green on its own; known errors first as strict `xfail` with their ID.

1. `test: cover operations, groups and CONV-0006`: the two groups of R-MSG (A13),
   CONV-0006, and the errors below as `xfail`.
2. `fix!: read an operation whole or refuse it`: A23, A21, A43, A42; one reader for
   both kinds of operation, without evaluating the text as Python; `from_strings`;
   `str` goes.
3. `feat!: allow any denominator and any finite group`: A25, A34; exact products and
   inverses; the check for a finite group.
4. `fix!: find the symmetry of a site on cell boundaries`: A39, A40, A41, A12, and
   the docstring of A13.
5. `fix!: refuse a symmetry that doesn't fit the lattice`: A22.

Commits 2 to 5 carry a `BREAKING CHANGE:` footer.

### Files

`qespace_crystallography/symmetry/`, `qespace_crystallography/crystal.py`;
`tests/symmetry/`, `tests/test_crystal.py`, and `tests/test_lattice.py` only for
renamed calls; `qespace_crystallography/config.py` only the docstring of
`geometric`; `ARCHITECTURE.md` and `README.md` where they describe it. Nothing
else, no dependency. `AUDIT.md`, `PLAN.md`, `decisions/` and `examples/` stay with
the advisor.

### Checks

| What | Against |
|---|---|
| reading | `1/2+x` = `x+1/2`; `1/2-x`; `x-1/2` = `x+1/2`; `x+3/2` = `x+1/2`; `x+1/2+1/2` = `x`; 1/12, 5/8; spaces; text → operation → text |
| refused, naming the string | empty field, `x+`, `x1/2`, `1/2`, `x/0`, `x, x, z`, three fields, text left over, other letters |
| (1, 0, 0) with θ = −1 | error; time reversal `x, y, z, -1` itself stays valid |
| g g⁻¹ = 1, exactly | every operation of NiO (128) and of Ia-3d; W with entries up to 4 |
| finite groups | the mirror with entry −2 is accepted; `-x, y, z` with `-x-y, y, z`, and a translation of 0.3333, are refused quickly |
| order of an operation | 1, 2, 3, 4, 6 and their products with inversion, also in a sheared cell |
| orbit × site symmetry = order of the group | P-1, a 3-fold axis at (1/3, 2/3, z), 4/mmm, NiO; also positions off by a whole cell or by 10⁻¹⁷ |
| GdMn₂O₅, NiO | R-MSG in `AUDIT.md`: operations, sites, moments; a z component on the first Gd site gives the warning |
| moments | CONV-0006 in a hexagonal cell; \|m\| the same on every site; (h, k, l) → W⁻ᵀ h |
| lattice and symmetry | a 4-fold axis in 4 × 5 × 6 Å refused; hexagonal, rhombohedral and monoclinic cells accepted; a difference on each side of the tolerance |
| two Python processes | the same order of operations |
| time | Ia-3d1' and NiO, before and after |
| the whole suite | 467 passed, 1 skipped before this step; none lost |

Also with numpy 1.23.3 and the newest numpy 2 (`DEV.md`, "Compatibility checks").

### Report

As in CLAUDE.md 1.3.5, with the numbers of the checks, and what in ADR-0001 and
ADR-0002 turned out wrong or missing.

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
