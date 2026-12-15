---
id: ADR-0001
title: Exact arithmetic for symmetry
status: accepted         # draft | accepted | superseded
date: 2026-12-15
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

Before this ADR was implemented, products of operations were exact, inverses
went through floats, and a position was transformed in floats and rounded back
to a denominator ≤ 1000. An input position was rounded the same way, silently
(`AUDIT.md` A14, A15).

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

**Reading a position** (maintainer, 2026-12-14 and 15). Text, integers and
fractions are kept exactly. A float is read as p/q if it is bit for bit the
float of p/q in its own type, with q up to a limit kept in `config` (default
48; 0 turns this off). Any other float is read by its shortest decimal. So the
float 1/3 is 1/3, while a printed 0.33333, or 1 − 2/3 computed in floats, is
kept as written. The limit only recognises a float; it never rounds one.

**Recognising a special position** (maintainer, 2026-12-15). A position is
never moved onto a special position. A crystal warns, once, about an atom that
lies within a distance of a special position, naming the site and the distance
measured with the metric of the lattice; and about atoms closer to each other
than a minimum distance, periodic images included, which is how a misread
special position usually shows. Both distances are kept in `config` (defaults
10⁻³ Å and 0.5 Å). The user gives the exact value as text or a fraction.

Every precision and limit used here is kept in `config`, read at call time,
so that a user can set it (maintainer, 2026-12-15).

The rules compared (shortest decimal, nearest fraction with a limit) and why a
limit alone fails:

| Rule | 0.1234 | 1/3 as a float | 0.3333 | 0.0004 |
|---|---|---|---|---|
| shortest decimal of the float | 617/5000 | 3333333333333333/10¹⁶ | 3333/10000 | 1/2500 |
| nearest, denominator ≤ 1000 (before) | 106/859 | 1/3 | 1/3 | 0 |
| nearest, denominator ≤ 10⁶ | 617/5000 | 1/3 | 3333/10000 | 1/2500 |
| the float of p/q, q ≤ 48, bit for bit; else shortest decimal (chosen) | 617/5000 | 1/3 | 3333/10000 | 1/2500 |

- A limit used for rounding is a patch for the cases found, not a rule: any
  limit fails for some input.
- The text "0.3333", the fraction 1/3 and the float 1/3 are three different
  inputs. Text and fractions can be kept exactly; only a float needs a rule.
- Read exactly, (0.3333, 0.6667, 0) gives 3 sites at a 3-fold axis instead of
  1. Published coordinates are rounded like this; the warnings point to them.
- The site symmetry alone doesn't fix the value. A special position can have
  free coordinates, as (t, t, z) on a mirror, and several values that round to
  the printed one can lie on the same symmetry element; the warning then names
  the element, such as (2y, y, ¼), and its nearest point.

## Consequences

- Implemented in `9995b89` (exact operations, any denominator, finite groups)
  and `d8b0b54` (exact positions, the reading rule, the warnings).
- Results changed. Positions moved back to the values given, by up to the old
  rounding: 1.2·10⁻⁵ of the cell for 0.20590, 4·10⁻⁴ for 0.0004. Atom counts
  changed where a position had been rounded onto a special one: an atom at
  0.0004 beside an inversion centre is two atoms, as given, not one.
- A published structure with rounded special positions now gives too many
  atoms, with two warnings, until its special coordinates are given as text or
  fractions. This is the price of never changing a value silently.
- A group is built only from operations that give a finite group, with a check
  that stops before a large table is made. A translation of 0.3333 as a
  generator alone would give 10 000 operations.
- Tested on the branches that implemented it:
  - an operation on a rational position gives a rational, without rounding;
  - g⁻¹ g r = r exactly, modulo a whole cell, for all operations of NiO (128)
    and of Ia-3d1′ (192);
  - groups with denominators 3, 4, 6, 8, 9 and 12 close;
  - the magnetic groups of GdMn₂O₅ (8 operations) and NiO (128) from
    Perez-Mato et al. (2015), with the sites and moments of GdMn₂O₅;
  - 30 multiplicities of general and special positions in P-1, P3, P4/mmm,
    P6₃/mmc and a subgroup of order 8, derived by hand, from fractions, text,
    floats and rounded decimals; orbit × site symmetry = order. The
    International Tables and the Bilbao server weren't available in the
    repository;
  - published coordinates, such as 0.06975 and 0.20590, read back as given;
  - a site put close to a special position on purpose stays where it is;
  - every fraction p/q with q ≤ 48 is recognised as a float, in float64 and
    float32; 200 000 random coordinates with five decimals are not;
  - numpy 1.23.3 and 2.5.5.
- To watch:
  - time: reading a float coordinate takes about 0.13 ms, so 1000 given
    atoms about 0.4 s; NiO builds in about 2.3 s, as before;
  - `mSymOp.transform_position` returns exact or float positions depending on
    the input (`AUDIT.md` A46), to settle with the names of ADR-0002.
