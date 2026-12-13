---
id: ADR-0002
title: The basis of a vector is explicit in its name
status: draft            # draft | accepted | superseded
date: 2026-12-12
supersedes:
superseded_by:
---

## Context

The same vector has different components in different bases: a position as
fractional coordinates or as Cartesian coordinates, a wavevector as
reciprocal-lattice coordinates or as Cartesian components, a magnetic moment
in Cartesian components or along the lattice axes. A name that does not say
which (`r`, `m`, `position`, `vector`) leaves the reader to guess, and a
wrong guess gives a wrong number without an error, most visibly in
non-orthogonal lattices. The maintainer keeps the basis explicit in names:
r_uvw and r_xyz, Q_hkl and Q_xyz, m_xyz (maintainer, 2026-12-12). It builds
on CONV-0001 (vectors and bases), CONV-0004 (the Cartesian frames) and
CONV-0005 (coordinates of atoms and moments).

State of the public API at `e548372` (listed with `inspect`):
- Explicit: the conversions between coordinate systems, named
  `<from>2<to>` with arguments `hkl`, `uvw`, `xyz`; the methods that take
  `hkl`; `rot_Rn(n_uvw, ...)`.
- Implicit: `Atom.r` (fractional) and `Atom.m` (Cartesian); the `position`
  arguments of symmetry operations and groups (fractional);
  `transform_axial_vec` and `transform_polar_vec` (`vector`, components
  along a, b, c, `AUDIT.md` A11); `get_angle_between_planes(v1, v2)`.
- Clash: `xyz` also names the coordinate-triplet notation of symmetry
  operations (`from_xyz_strings`, `xyz_str`), where it does not mean
  Cartesian components.
- Basis-free: the generic helpers of `utils.linalg` (rotations, norms,
  angles) work in any orthonormal frame.

## Options

1. **The basis as a suffix of every public name that holds vector
   components.** A fixed set of suffixes:
   - `_uvw`: fractional coordinates of the direct lattice;
   - `_hkl`: fractional coordinates of the reciprocal lattice;
   - `_xyz`: Cartesian components in the crystal's frame;
   - `_lab`: Cartesian components in the lab frame of an oriented crystal.

   The quantity comes first, the basis second: `r_uvw`, `r_xyz`, `Q_hkl`,
   `Q_xyz`, `m_xyz`. Applies to arguments, attributes, properties and
   return values named in docstrings. A name without a suffix holds no
   vector components (a magnitude such as |Q|, a scalar, a matrix named by
   its own symbol). Generic linear-algebra helpers that work in any
   orthonormal frame keep basis-free names and say so in their docstring.
   The coordinate-triplet notation of operations is not called `xyz`.
   - Easier: the basis is visible at every call site; mixing bases is
     visible in review; the conversions read as `r_xyz = uvw2xyz(r_uvw)`.
   - Harder: renames in the public API (breaking, CLAUDE.md 9.2), softened
     by deprecated aliases while the version is 0.y; capitals for physics
     symbols (`Q_hkl`) go against PEP 8 argument names and need a linter
     exception.
2. **The basis in docstrings only.** Names stay as they are; every docstring
   states the basis of each vector (CLAUDE.md 6.5 already asks for units and
   frames).
   - Easier: no renames.
   - Harder: the basis is invisible at the call site; the existing implicit
     names (`r`, `m`, `position`, `vector`) stay ambiguous.

## Decision

MS: lab or crystal, direct or reciprocal, fractional or cartesian. Do we want to encode all uniquely?
OPEN: the maintainer chooses. The advisor recommends Option 1, which is the
maintainer's stated practice.

OPEN: the suffix for moments given along the unit vectors of the direct
basis (CONV-0005, Option 2), if that option is chosen.

OPEN: the new name of the coordinate-triplet notation (e.g. "triplet").

## Consequences

- With Option 1, `Atom`'s position and moment, the position and vector
  arguments of operations and groups, and the arguments of
  `get_angle_between_planes` are renamed; the triplet constructors of
  operations and groups are renamed. Each rename keeps a deprecated alias
  for one minor version.
- Every new public name that holds vector components takes a suffix from
  the set above; review checks it.
- Downstream packages follow the same suffixes where they hand vectors to
  this one, so the basis stays explicit across the boundary.
- Tests: a check over the public API that every argument, attribute and
  property holding vector components ends with one of the suffixes, with an
  explicit list of basis-free exceptions.
