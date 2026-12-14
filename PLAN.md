# Plan

1. [x] Borrow CLAUDE.md from established projects.
2. [x] Clean up pyproject.toml
3. [x] Crawl over the package and finalize cleanup (`chore/trim-leftovers`,
   merged in `dfae0d7`). Open findings in `AUDIT.md`.
4. [x] Record the conventions as CONVs (accepted 2026-12-14). ADR-0001 and
   ADR-0002 stay drafts until they are implemented.
5. [ ] Fix the `AUDIT.md` findings, in this order (proposed by the advisor; each
   step gets its own *Now*, branch and OK):
   1. decisions by the maintainer: the licence and the numpy floor with
      `qespace_instrument` (A20); whether a lattice can be changed after it is
      made (A19); how changed units and names are released (A35);
   2. lattice and orientation: A8, A9, A10, A18, A19, A26, A27, A32, the light
      import A31, and the tests of CONV-0001 to CONV-0005 (A37), checked against
      R-UB and the needs N1 to N8 in `AUDIT.md`;
   3. symmetry: A12, A13, A21 to A25, A34, the test of CONV-0006 (A37), then
      ADR-0001 with its tests (A14 to A16);
   4. names, atoms and bonds: ADR-0002, A1, A11, A17, A28, A29, A33;
   5. documentation and clean-up: the rest.

## Now: extract the conventions as draft CONVs

**Goal.** Every physics convention the code follows today is written down as a
draft CONV in `decisions/conventions/`, in physics terms, so the maintainer
can accept, change or reject each one. `ARCHITECTURE.md` stops stating
conventions and points to the CONVs (`AUDIT.md` A7). No code or test changes.

**Who.** The advisor (CLAUDE.md 11.1): CONVs are decisions, written by the
advisor and accepted only by the maintainer. A CONV defines the physics, never
how the code exposes it (names, arguments, shapes).

**Branch:** `docs/conventions`, cut from `main` at the commit of this plan.

### Method

1. Each CONV follows `decisions/conventions/_template.md` (copied by the
   maintainer from qespace_cft): *Statement*, *Rationale*, *Consequences*,
   `owner: qespace_crystallography`. The *Statement* is in physics terms
   only: no function, argument or array shape, so `A.T @ B = 2πI` is
   written as aᵢ·bⱼ = 2πδᵢⱼ.
2. A CONV states the intended physics, not the state of the code. What the code
   does is measured through the public API, on cases where the alternatives
   give different numbers (e.g. a triclinic lattice); where it differs from the
   CONV, that is a finding for `AUDIT.md`.
3. Where the code leaves a choice open, or does two things, the CONV says so
   as `OPEN:`. The advisor proposes; the maintainer decides.
4. A CONV is compared with the conventions of other packages and of the
   workspace; a difference is raised with the maintainer. It cites only a
   research convention it follows (`research:CONV-xxxx`), once, in the
   *Rationale*, saying what is taken from it, and can be understood without it.
   It never cites a convention of another package (maintainer, 2026-12-14). Last compared by the QESPACE advisor on
   2026-12-14.
5. Every CONV is `status: draft`. Its test (CLAUDE.md 7.6) is written after
   acceptance, by an implementer. A CONV holds no test, no numbers from runs
   and no state of the code; those go to `AUDIT.md`.
6. A CONV stands alone: it cites no other CONV of this package, unless the
   convention cannot be stated without it (maintainer, 2026-12-12).
7. Where the maintainer has not chosen between alternatives, the draft has
   an *Options* section: each option with its full consequences, the code's
   current behaviour and the advisor's recommendation named.
8. Wording: "lattice parameters", never "lattice constants": they change with
   temperature and pressure (maintainer, 2026-12-12).

### State (2026-12-14)

| Record | Content | Open |
|---|---|---|
| CONV-0001 | vectors as columns, matrices of vectors, rotations | |
| CONV-0002 | units | |
| CONV-0003 | 2π in the reciprocal basis (settled) | |
| CONV-0004 | Cartesian frame of the crystal: a ∥ x, c* ∥ z (settled) | |
| CONV-0005 | orientation U and UB | |
| CONV-0006 | symmetry operations, magnetic moment, (h, k, l) | |
| ADR-0001 | exact arithmetic (chosen) | how decimals are read and special positions recognised, `AUDIT.md` A16 |
| ADR-0002 | basis suffixes in names | the two meanings of `abc`; whether `mSymOp.str` stays; tried in the implementation before it is accepted |

No CONV, by the maintainer's decision or for lack of a use:
- coordinates of atoms and moments: in CONV-0004, ADR-0001 and ADR-0002;
- space-group settings, BNS and OG: an ADR when group tables are added;
- spin against moment: held by another package, `AUDIT.md` A17;
- propagation vector k and the sign of its phase: nothing here uses it; it
  belongs to the package for spin waves, and returns here only if magnetic
  structures with k are described by this package;
- atom ordering (`AUDIT.md` A1) and hashing of operations: design.

### Commits

1. `docs: add templates for CONVs and ADRs`: the maintainer's copies in
   `decisions/conventions/_template.md` and `decisions/adr/_template.md`,
   adapted to this package: `owner: qespace_crystallography`, and the
   references to qespace_cft's ADR-0004 replaced by CLAUDE.md (CONV defines
   physics, ADR design). Nothing else changes in them.
2. One commit per CONV, then the revisions after the maintainer's review.
3. `docs: point ARCHITECTURE.md to the conventions`: the "Key conventions"
   table goes; design notes that are not conventions stay.

All are done. Left: the maintainer accepts the records (`status: accepted`) and
merges the branch.

### Report

`git log --oneline main..docs/conventions`; per CONV the evidence run and
the `OPEN:` items; new `AUDIT.md` findings; `git diff main...docs/conventions`.
