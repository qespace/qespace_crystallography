---
id: CONV-0004
title: Cartesian frame of the crystal
status: draft            # draft | accepted | superseded
owner: qespace_crystallography
supersedes:
superseded_by:
---

## Statement

A crystal carries one right-handed Cartesian frame (x, y, z), the same for
direct and reciprocal space. With A the matrix of the direct basis vectors
(a, b, c) and B that of the reciprocal ones (a*, b*, c*), both in this frame,

    r_xyz = A (u, v, w)ᵀ,    Q_xyz = B (h, k, l)ᵀ.

OPEN: how the frame is attached to the lattice, one of the options below.

## Options

1. **a ∥ x, b in the xy plane.** a along +x, b·y > 0, c·z > 0; then
   c* is along +z. A is upper triangular, B lower triangular.
   - The frame of PDB files (format 3.3, SCALEn record; it cites no source)
     and of the DIALS orthogonalisation.
   - The ab plane is the xy plane, so moments and bonds of layered
     structures read simply.
   - The code does this; nothing changes.
2. **a* ∥ x, b* in the xy plane.** a* along +x, b*·y > 0, c*·z > 0; then
   c is along +z. B is upper triangular, A lower triangular.
   - The frame of Busing and Levy (1967).
   - The (h k 0) plane is the xy plane.
   - Cartesian components of positions, moments and tensors change in every
     lattice where a and a* aren't parallel or b and b* differ in direction.

The advisor recommends Option 1.

## Rationale

The lattice parameters fix lengths and angles only. The attachment must be
chosen before anything can be given in Cartesian components.

To read (chapters from the advisor's memory; OPEN: to be checked by the
maintainer):
- International Tables, Vol. B, Chapter 3.3 (molecular modelling and
  graphics): orthogonalisation of crystal coordinates. The first to check.
- International Tables, Vol. B, Chapter 1.1: direct and reciprocal bases.
- International Tables, Vol. D, Chapter 1.1: orthonormal axes for the tensors
  of physical properties, which may follow yet another choice.
- W. R. Busing and H. A. Levy, Acta Cryst. 22, 457 (1967),
  DOI 10.1107/S0365110X67000970.

## Consequences

- The choice changes the Cartesian components of moments and tensors. It
  doesn't change |Q|, angles, (u, v, w), (h, k, l), or the UB matrix of a
  crystal mounted with given reflections.
- Both options give the same axes in an orthorhombic, tetragonal or cubic
  lattice. They differ whenever a and a*, or b and b*, aren't parallel.
