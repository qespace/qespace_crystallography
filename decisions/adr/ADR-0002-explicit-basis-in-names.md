---
id: ADR-0002
title: The basis of a vector is explicit in its name
status: draft            # draft | accepted | superseded
date: 2026-12-14
supersedes:
superseded_by:
---

## Context

The same vector has different components in different bases. A name that does
not say which (`r`, `m`, `position`, `vector`) leaves the reader to guess,
and a wrong guess gives a wrong number without an error, most visibly in
non-orthogonal lattices. The maintainer keeps the basis explicit: r_uvw and
r_xyz, Q_hkl and Q_xyz, m_xyz (2026-12-12). It builds on CONV-0004 (the
crystal frame), CONV-0005 (the sample frame) and CONV-0006 (moments).

Today the conversions name their basis (`hkl`, `uvw`, `xyz`), while the
position and moment of an atom and the arguments of symmetry operations
don't. `xyz` also names the coordinate triplets of symmetry operations,
where it doesn't mean Cartesian components.

## Options

1. **The basis as a suffix of every public name that holds vector
   components.**
   - Easier: the basis is visible where the name is used; mixing bases shows
     in review.
   - Harder: renames in the public API; capitals for physics symbols
     (`Q_hkl`) need a linter exception.
2. **The basis in docstrings only.**
   - Easier: no renames.
   - Harder: invisible where the name is used; `r` and `m` stay ambiguous.

## Decision

Option 1 (maintainer, 2026-12-12). The quantity comes first, the basis second:

| Suffix | Components | Examples |
|---|---|---|
| `_uvw` | fractional, direct lattice | `r_uvw` |
| `_hkl` | fractional, reciprocal lattice | `Q_hkl` |
| `_xyz` | Cartesian, crystal frame | `r_xyz`, `Q_xyz`, `m_xyz` |
| `_sample` | Cartesian, sample frame | `Q_sample` |
| `_lab` | Cartesian, lab frame; kept for packages that know the instrument | `Q_lab` |

These are unique without encoding every property:

- Fractional components need no frame: they stay the same however the crystal
  is turned.
- Direct or reciprocal follows from the quantity (r, m or Q).
- Only Cartesian components need a frame.

A magnetic moment is given in Cartesian components only, `m_xyz`.

These carry no suffix, and their docstring names the bases instead:

- matrices with a symbol of their own, such as A, B, U and UB;
- scalars, such as |Q|;
- generic linear-algebra helpers that work in any orthonormal frame.

A symmetry operation alone holds no lattice, so it can't transform `m_xyz`.
The lattice comes from the crystal or is given with the moment.

OPEN: the new name of the coordinate triplets of operations (e.g.
"triplet"), so that `xyz` means Cartesian components only.

## Consequences

- The position and moment of an atom, the vector arguments of operations and
  groups, and the triplet constructors are renamed. This breaks the public
  API (CLAUDE.md 9.2); a deprecated alias stays for one minor version.
- Moments from sources that give components along a, b, c, such as magnetic
  CIF files, are converted where they are read, by the formula of CONV-0006.
- Every new public name that holds vector components takes a suffix from the
  table; a test goes over the public API, with a list of exceptions. The test
  sees the spelling only, not whether the suffix is true.
