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
| `_uvw` | fractional, direct lattice | `r_uvw`, `d_uvw`, `n_uvw` |
| `_hkl` | fractional, reciprocal lattice | `Q_hkl` |
| `_xyz` | Cartesian, crystal frame | `r_xyz`, `Q_xyz`, `m_xyz`, `g_xyz` |
| `_sample` | Cartesian, sample frame | `Q_sample` |
| `_lab` | Cartesian, lab frame; kept for packages that know the instrument | `Q_lab` |
| `_abc` | along unit vectors parallel to a, b, c; only to read published values | `m_abc` |

These are unique without encoding every property:

- Fractional components need no frame: they stay the same however the crystal
  is turned.
- Direct or reciprocal follows from the quantity (r, m or Q).
- Only Cartesian components need a frame.

Further rules (maintainer, 2026-12-14; the cases are in
`examples/adr_0002_names.md`):

- **`n` is only the index of a unit cell**, the integer triplet `n_uvw`. Axes of
  rotations and normals of planes are `axis_...`.
- **A name doesn't say that components are integers.** A function that needs
  integers checks for them.
- **`_xyz` is always the crystal frame**, also for a mounted crystal. The sample
  frame has its own conversions, `hkl2sample` and `uvw2sample`.
- **A conversion names both bases**, and its inverse swaps them: `hkl2sample` and
  `sample2hkl`. From the crystal to the sample frame there is none: it is U.
- **A magnetic moment is stored as `m_xyz` only.** A lattice offers a conversion
  from `_abc`, `abc2xyz`, so a published moment is converted where the atom is
  made. Nothing stores or returns `_abc`.
- **Tensors take the same suffixes as vectors**, such as `g_xyz` for the
  g-tensor: their components have a frame too.

These carry no suffix, and their docstring names the bases instead:

- matrices with a symbol of their own, such as A, B, U and UB;
- scalars, such as |Q|;
- generic linear-algebra helpers that work in any orthonormal frame.

A symmetry operation alone holds no lattice, so it can't transform `m_xyz`.
The lattice comes from the crystal or is given with the moment.

The text form of an operation is its string, `from_string` and `to_string`, and
a group is made with `from_strings`. The notation stays out of the name and is
documented by each class: a coordinate triplet, with time reversal ±1 as a
fourth field for magnetic operations. `xyz` then means Cartesian components only
(maintainer, 2026-12-14).

The property `str` of a magnetic operation, which repeats `to_string`, goes
(maintainer, 2026-12-15).

## Consequences

- The position and moment of an atom, the vector arguments of operations and
  groups, and the constructors of groups from strings are renamed. This breaks
  the public API (CLAUDE.md 9.2). Nothing is released yet, so no deprecated
  aliases are kept (maintainer, 2026-12-14).
- Moments from sources that give components along a, b, c, such as magnetic
  CIF files, are converted by the formula of CONV-0006. The lattice must exist
  before the atom.
- `abc` is only a suffix. The lengths and angles of a lattice are called `lengths`
  and `angles`.
- For a mounted crystal, code that reads `_xyz` as the sample frame gets other
  numbers.
- The lattice follows this ADR since `1e0b48e`; atoms, operations and groups don't
  yet.
- The name of a string doesn't show its notation, so the docstring and the error
  do: three fields given to a magnetic operation say that the time reversal is
  missing.
- Every new public name that holds vector components takes a suffix from the
  table; a test goes over the public API, with a list of exceptions. The test
  sees the spelling only, not whether the suffix is true.
- This ADR is tried in the implementation before it is accepted (CLAUDE.md
  11.5). Tests with numbers, on an oblique lattice: every conversion and its
  inverse; `_xyz` and `_sample` differ for a mounted crystal and `_xyz` equals
  that of the unmounted one; a published moment keeps its magnitude.
