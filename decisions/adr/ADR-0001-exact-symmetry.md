---
id: ADR-0001
title: Exact arithmetic for symmetry
status: draft            # draft | accepted | superseded
date: 2026-12-12
supersedes:
superseded_by:
---

## Context

Symmetry operations act on fractional coordinates with integer matrices and
rational translations, and positions on special sites are rational numbers
(1/3, 1/4, 1/6, ...). Held as rationals, products of operations, generated
positions and the equality of sites are exact: groups close and sites are
deduplicated without comparing floats against a tolerance. This was the
reason the symmetry package was written (maintainer, 2026-12-12). It builds
on CONV-0005 (positions in fractional coordinates, reduced to [0, 1)) and
CONV-0006 (operations {W|w}, translations reduced to [0, 1)). CLAUDE.md 6.7
keeps them exact "where the design says so"; this ADR says where.

State of the code at `e548372` (measured through the public API, see
`AUDIT.md` A14, A15):
- Operations are exact: W is held as integers, w as rationals. Products,
  hashing and equality of operations use these exact parts, so group
  generation never compares floats.
- Atoms hold their position as rationals; equality and ordering of atoms
  compare them exactly.
- Applying an operation to a position is done in floats, even for rational
  input, and the atom rounds the result back to the nearest rational with
  denominator ≤ 1000. Exact by rounding, not by arithmetic.
- A position given as a decimal is rounded the same way: 0.98765 is stored
  as 80/81, silently.
- The inverse of an operation goes through a floating-point matrix inverse
  and rounds the translation to denominator ≤ 6.
- Lattices, Cartesian vectors and magnetic moments are floats.

Constraints: numpy only (CLAUDE.md 3.3.1); numpy 1 and 2 (CLAUDE.md 6.9:
convert numpy scalars with `float()` before a rational); tolerances from one
config place (CLAUDE.md 6.8); no value changed silently (CLAUDE.md 4.2).

## Options

1. **Exact end to end.** Integer matrices, rational translations and
   rational positions; operations act on rational positions in exact
   arithmetic, and their inverses are computed exactly (W is unimodular, so
   its inverse is an integer matrix). Floats appear only where Cartesian
   quantities are made. A decimal position is taken exactly as written
   (0.1234 is 617/5000). Recognising a special position from a rounded
   decimal (0.3333 as 1/3) is an explicit step, with a tolerance from the
   config, that logs what it changed.
   - Easier: results are exact by construction; no hidden denominator
     limit; input is never altered silently.
   - Harder: rational arithmetic is slower than floats; large structures or
     big groups may need a float path for speed; rationals must be kept out
     of numerical kernels and converted once at the boundary.
2. **The current hybrid, written down.** Exact operations; applying them in
   floats and rounding back to rationals with a stated denominator limit,
   which becomes a documented tolerance in the config.
   - Easier: no code change; float speed for transforms.
   - Harder: a stored position can differ from the input; correctness rests
     on the limit being large enough for every real position and small
     enough to absorb float error; two different exactness rules in one
     package.

## Decision

MS: 1
OPEN: the maintainer chooses. The advisor recommends Option 1: exactness by
construction is the reason the symmetry package exists, and Option 2 keeps
a silent change of input values, against CLAUDE.md 4.2.

What stays float under either option: lattice parameters and matrices,
Cartesian coordinates and wavevectors, magnetic moments, and everything
derived from them.

## Consequences

- With Option 1, the transform of positions, the inverse of operations and
  the reading of positions change (`AUDIT.md` A14, A15); generated positions
  stay the same where the old rounding was right, and differ where it was
  not. Stored positions read back exactly as given, which can change
  results by up to the old rounding (≈ 10⁻⁶ in fractional units).
- Anything that compares positions or operations does it on the exact
  values; a tolerance appears only at the explicit special-position step.
- Tests: an operation applied to a rational position gives a rational,
  without rounding; a position given as a decimal reads back exactly; the
  inverse of every operation of a large group composes with it to the
  identity exactly; group closure for a group with denominators 3, 4 and 6.
- To watch: the speed of generating large structures, measured before and
  after.
