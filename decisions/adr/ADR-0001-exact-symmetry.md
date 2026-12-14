---
id: ADR-0001
title: Exact arithmetic for symmetry
status: draft            # draft | accepted | superseded
date: 2026-12-14
supersedes:
superseded_by:
---

## Context

Symmetry operations act on fractional coordinates with integer matrices and
rational translations, and special positions are rational numbers (1/3, 1/4,
...). Held as rationals, products of operations, generated positions and the
equality of sites are exact: groups close and sites are told apart without a
tolerance. This is why the symmetry package was written (maintainer,
2026-12-12). It builds on CONV-0006 (symmetry operations).

Today the operations are exact, but a position is transformed in floats and
rounded back to a denominator ≤ 1000, and an input position is rounded the
same way, silently (`AUDIT.md` A14, A15).

Constraints: numpy only (CLAUDE.md 3.3.1); numpy 1 and 2 (6.9); tolerances
from one config place (6.8); no value changed silently (4.2).

## Options

1. **Exact end to end.** Integer matrices, rational translations and rational
   positions; operations act on them in exact arithmetic, their inverses
   included. Floats appear only where Cartesian quantities are made.
   - Easier: exact by construction; input never altered silently.
   - Harder: slower than floats; the reading of decimals needs a rule (below).
2. **The current hybrid, written down.** Exact operations, applied in floats
   and rounded back with a stated denominator limit.
   - Easier: no code change; speed.
   - Harder: a stored position can differ from the input; correctness rests
     on the limit.

## Decision

Option 1 (maintainer, 2026-12-13).

- Positions and translations are reduced to [0, 1) in each coordinate, in
  exact arithmetic. This chooses one representative of the sites r + T, with
  T a lattice vector.
- Lattice parameters and matrices, Cartesian coordinates, wavevectors and
  magnetic moments stay floats.

**OPEN: how a decimal position becomes a rational.** No rule is known to be
right in every case, so this stays open until it is implemented and tested
(maintainer, 2026-12-14). Known so far:

| Rule | 0.1234 | 1/3 as a float | 0.3333 |
|---|---|---|---|
| exactly as written | 617/5000 | 3333333333333333/10¹⁶, wrong | 3333/10000 |
| nearest, denominator ≤ 1000 (now) | 106/859, altered | 1/3 | 1/3, silently |
| nearest, denominator ≤ 10⁶ | 617/5000 | 1/3 | 3333/10000 |

- A limit is a patch for the cases found, not a rule: any limit fails for
  some input.
- Read exactly, (0.3333, 0.6667, 0) on a 3-fold axis gives 3 sites instead
  of 1. Recognising a special position is therefore needed, and it must say
  what it changed. Comparing the site with its own images under the group is
  a candidate that needs no limit on denominators.

## Consequences

- The transform of positions, the inverse of operations and the reading of
  positions change. Results can move by up to the old rounding, about 10⁻⁶
  in fractional units.
- The reduction to [0, 1) loses the cell. In a structure with a propagation
  vector the moment at r and at r + T differ, so such a structure needs the
  cell kept beside the position.
- This ADR is a cornerstone and is accepted only after thorough tests, on the
  branch that implements it. At least: an operation on a rational position
  gives a rational without rounding; g g⁻¹ is exactly the identity for every
  operation of large groups; groups with denominators 3, 4, 6 and 8 close;
  multiplicities of general and special positions against the International
  Tables or the Bilbao server, with the input as fractions, floats and
  rounded decimals; coordinates from published structures read back as
  given, or the change is reported; numpy 1 and 2.
- To watch: the speed of generating large structures, before and after.
