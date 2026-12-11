# Plan

1. [x] Borrow CLAUDE.md from established projects.
2. [x] Clean up pyproject.toml
3. [x] Crawl over the package and finalize cleanup (`chore/trim-leftovers`,
   merged in `dfae0d7`). Open findings in `AUDIT.md`.
4. [ ] Record the conventions the code follows as draft CONVs. **Now**, below.
5. [ ] Fix the `AUDIT.md` findings the maintainer selects.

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
2. A CONV records what the code **does**, measured by running the public API
   on cases where the alternatives give different numbers (e.g. a triclinic
   lattice for frames). The *Rationale* says in a sentence that this is the
   behaviour of the code at a given commit; the commands and numbers go in
   the branch report, not in the CONV. What the docs say but the code does
   not do is a finding for `AUDIT.md`, not a CONV.
3. Where the code leaves a choice open, or does two things, the CONV says so
   as `OPEN:`. The advisor proposes; the maintainer decides.
4. No convention is adopted from the qespace workspace: none is drafted there
   for this package yet (maintainer, 2026-12-11), so no CONV cites a
   `research:` ID. Alternatives and references go in the *Rationale*.
5. Every CONV is `status: draft`. Its test (CLAUDE.md 7.6) is written after
   acceptance, by an implementer; the *Consequences* say what it must check.
6. A CONV stands alone: it cites no other CONV of this package, unless the
   convention cannot be stated without it (maintainer, 2026-12-12).
7. Where the maintainer has not chosen between alternatives, the draft has
   an *Options* section: each option with its full consequences, the code's
   current behaviour and the advisor's recommendation named.
8. Wording: "lattice parameters", never "lattice constants": they change with
   temperature and pressure (maintainer, 2026-12-12).

### Candidates

From the "Key conventions" table of `ARCHITECTURE.md` and the list in
CLAUDE.md 4.1. Numbers are assigned in this order.

| CONV | Physics | Known from the code |
|---|---|---|
| 0001 | Vectors and matrices of vectors (adapted from qespace_cft:CONV-0002, read on the maintainer's one-time allowance) | basis vectors as columns, `xyz = A uvw` |
| 0002 | Units: lengths, angles, Q, magnetic moments | Å and degrees in `lattice_parameters` |
| 0003 | 2π in the reciprocal basis and in Q·r | `A.T @ B = 2πI`, also triclinic |
| 0004 | Cartesian frame of the direct and reciprocal basis; UB (`LatticeOriented`) | a ∥ x, b in xy, c* ∥ z |
| 0005 | Coordinates: positions in uvw, reduced to [0, 1); moments in xyz | positions as `Fraction`, moments Cartesian |
| 0006 | Symmetry operations: xyz notation, translation reduction, time reversal (±1, sign meaning), action on axial vectors | four-field strings, `+1` = no reversal |
| 0007 | Space-group settings and origin choices; magnetic-group notation (BNS / OG) | to measure; expected `OPEN:` |

Not CONVs: atom ordering (`AUDIT.md` A1) and the hashing of operations are
design, for ADRs once decided.

### Commits

1. `docs: add templates for CONVs and ADRs`: the maintainer's copies in
   `decisions/conventions/_template.md` and `decisions/adr/_template.md`,
   adapted to this package: `owner: qespace_crystallography`, and the
   references to qespace_cft's ADR-0004 replaced by CLAUDE.md (CONV defines
   physics, ADR design). Nothing else changes in them.
2. One commit per CONV, `docs(conv): draft CONV-000x <topic>`.
3. `docs: point ARCHITECTURE.md to the conventions`: the "Key conventions"
   table goes; design notes that are not conventions stay.

Stop and report after about 5 commits (CLAUDE.md 1.3.4); the rest follows on
the same branch after the review.

### Report

`git log --oneline main..docs/conventions`; per CONV the evidence run and
the `OPEN:` items; new `AUDIT.md` findings; `git diff main...docs/conventions`.
