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
rational translations. With positions held as rationals too, products of
operations, generated positions and the equality of sites are exact: groups
close and sites are told apart without a tolerance. This is why the symmetry
package was written (maintainer, 2026-12-12). It builds on CONV-0006.

Exact arithmetic keeps the value it is given. It can't tell which value was
meant: a published 0.3333 may stand for 1/3. These are two questions, and
this ADR treats them apart.

Today products of operations are exact. Inverses go through floats, and a
position is transformed in floats and rounded back to a denominator ≤ 1000.
An input position is rounded the same way, silently (`AUDIT.md` A14, A15).

Constraints: numpy only (CLAUDE.md 3.3.1); numpy 1 and 2 (6.9); tolerances
from one config place (6.8); no value changed silently (4.2).

## Options

1. **Exact end to end.** Integer matrices, rational translations and rational
   positions; operations act on them in exact arithmetic, their inverses
   included. Floats appear only where Cartesian quantities are made.
   - Easier: exact by construction; no limit on denominators.
   - Harder: slower than floats; the reading of decimals needs a rule (below).
2. **The current hybrid, written down.** Operations applied in floats and
   rounded back with a stated denominator limit.
   - Easier: no code change; speed.
   - Harder: a stored position can differ from the input, and two sites can
     become one.

## Decision

Option 1 (maintainer, 2026-12-13).

- Positions and translations are reduced to [0, 1) in each coordinate, in
  exact arithmetic. In the cell of CONV-0006 nothing is lost: r and r + T
  carry the same moment. Where the cell itself matters, as for a neighbour or
  a bond, its integers are kept beside the position.
- Denominators have no limit and no list of allowed values. A limit applies only
  to recognising a float, below.
- Exact values can be read back as exact values, after a transformation too.
- Recognising a special position is a step of its own, apart from the
  arithmetic. It never changes a position without saying so.
- Lattice parameters and matrices, Cartesian coordinates, wavevectors and
  magnetic moments stay floats.

**OPEN: how a decimal position becomes a rational, and how a special position
is recognised.** No rule is known to be right in every case, so both stay open
until they are implemented and tested (maintainer, 2026-12-14). Known so far:

| Rule | 0.1234 | 1/3 as a float | 0.3333 | 0.0004 |
|---|---|---|---|---|
| shortest decimal of the float | 617/5000 | 3333333333333333/10¹⁶ | 3333/10000 | 1/2500 |
| nearest, denominator ≤ 1000 (now) | 106/859 | 1/3 | 1/3 | 0 |
| nearest, denominator ≤ 10⁶ | 617/5000 | 1/3 | 3333/10000 | 1/2500 |
| the float of p/q, q ≤ 48, bit for bit; else shortest decimal | 617/5000 | 1/3 | 3333/10000 | 1/2500 |

The last row is the rule chosen for the implementation (maintainer, 2026-12-15),
with the limit in `config`. It recognises only a float typed as a fraction, such
as 1/3; a printed decimal, or a float close to 1/3 only by arithmetic, such as
1 − 2/3, is kept as written, and the crystal warns near a special position.

- A limit is a patch for the cases found, not a rule: any limit fails for
  some input.
- The text "0.3333", the fraction 1/3 and the float 1/3 are three different
  inputs. Text and fractions can be kept exactly; only a float needs a rule.
- Read exactly, (0.3333, 0.6667, 0) gives 3 sites at a 3-fold axis instead of
  1. Published coordinates are rounded like this, so recognition is needed.
- The site symmetry alone doesn't fix the value. A special position can have
  free coordinates, as (t, t, z) on a mirror, and several values that round to
  the printed one can lie on the same symmetry element.
- A distance to a special position is measured with the metric of the lattice,
  not coordinate by coordinate.

## Consequences

- The transform of positions, the inverse of operations and the reading of
  positions change, and so can results. Positions move by up to the old
  rounding: 1.2·10⁻⁵ for 0.20590, 4·10⁻⁴ for 0.0004. The number of sites can
  change: today an atom at 0.0004 beside an inversion centre becomes one atom
  on it, without a warning.
- A group is built only from operations that give a finite group, with a check
  that stops before a large table is made. A translation of 0.3333 as a
  generator alone gives 10 000 operations.
- This ADR is a cornerstone and is accepted only after thorough tests, on the
  branch that implements it. At least:
  - an operation on a rational position gives a rational, without rounding;
  - g g⁻¹ is exactly the identity for every operation of large groups;
  - groups with denominators 3, 4, 6, 8, 9 and 12 close;
  - the magnetic groups of GdMn₂O₅ (8 operations) and NiO (128) from
    Perez-Mato et al. (2015), with their sites and moments;
  - multiplicities of general and special positions against the International
    Tables or the Bilbao server, from fractions, text, floats and rounded
    decimals;
  - published coordinates, such as 0.06975 and 0.20590, read back as given or
    the change is reported;
  - a site put close to a special position on purpose stays where it is;
  - numpy 1 and 2.
- To watch: time and memory for large groups and structures, before and after.
