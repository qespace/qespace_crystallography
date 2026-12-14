---
id: CONV-0004
title: Cartesian frame of the crystal
status: accepted         # draft | accepted | superseded
owner: qespace_crystallography
supersedes:
superseded_by:
---

## Statement

A crystal carries one right-handed Cartesian frame (x, y, z), the same for
direct and reciprocal space:

- a is along +x;
- b is in the xy plane, with y > 0;
- c has z > 0, so c* is along +z.

With A the matrix of the direct basis vectors (a, b, c) and B that of the
reciprocal ones (a*, b*, c*), both in this frame,

    r_xyz = A (u, v, w)ᵀ,    Q_xyz = B (h, k, l)ᵀ.

## Rationale

One right-handed frame for both spaces, with A and B as above, follows
research:CONV-0003. That record leaves open how the frame is attached to the
lattice; a along +x and c* along +z are the maintainer's choice (2026-12-14).
The International Tables don't set one attachment for general use. These
sources use the same one:
- the magnetic CIF dictionary, for moments in Cartesian components
  (`_atom_site_moment.Cartn`);
- PDB files (format 3.3, SCALEn record);
- the orthogonalisation in DIALS.

Alternative: a* along +x, b* in the xy plane, so c is along +z (W. R. Busing
and H. A. Levy, Acta Cryst. 22, 457 (1967), DOI 10.1107/S0365110X67000970).
It suits scattering planes (h k 0); the frame above suits layered structures,
whose ab plane is the xy plane.

## Consequences

- A is upper triangular, B lower triangular, and det A > 0.
- b* isn't along y and b isn't either, unless the angles of the cell make it
  so.
- Another choice of a, b, c for the same crystal turns the frame. Cartesian
  components from two settings can't be compared directly.
- The two frames give the same axes when a ∥ a* and b ∥ b*, as in an
  orthorhombic lattice. Otherwise Cartesian moments and tensors differ, while
  |Q|, angles, (u, v, w) and (h, k, l) don't.
