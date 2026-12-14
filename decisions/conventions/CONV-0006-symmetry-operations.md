---
id: CONV-0006
title: Symmetry operations and time reversal
status: draft            # draft | accepted | superseded
owner: qespace_crystallography
supersedes:
superseded_by:
---

## Statement

**Cell.** The basis vectors a, b, c are translations of the crystal that keep
its magnetic moments too. Operations that differ by a whole cell are the same.
A translation that holds only with time reversal is an operation of its own,
with a fractional w.

**Operation.** A symmetry operation is g = ({W|w}, θ). W is an integer matrix
and w a translation, in fractional coordinates of that cell and from one
origin; θ = −1 if the operation reverses time, θ = +1 if it doesn't. W keeps
the metric tensor G of the lattice: Wᵀ G W = G.

R = A W A⁻¹ is the rotation part in Cartesian components, with A the matrix
of the direct basis vectors. The operation acts on

- a position: r′ = W r + w, in fractional coordinates;
- a magnetic moment: m′ = θ det(R) R m, in Cartesian components;
- a vector of reciprocal space: h′ = W⁻ᵀ h, with h = (h, k, l)ᵀ.

m is the magnetic moment, not the spin or the angular momentum.

**Order.** Operations compose from right to left, (g₁g₂)(r) = g₁(g₂(r)):

    {W₁|w₁}{W₂|w₂} = {W₁W₂ | W₁w₂ + w₁},    θ = θ₁θ₂.

## Rationale

The magnetic moment is an axial vector that changes sign with time: a proper
rotation turns it, inversion leaves it, time reversal reverses it. An integer
W keeps groups exact (maintainer, 2026-12-14).

Alternatives:
- a prime for time reversal (2′), with the same content;
- the OG description, where the cell is that of the crystal without moments
  and a whole cell vector can reverse them;
- fractions in W, which would allow every centred cell.

References:
- International Tables, Vol. A (2016), Section 1.2.2: operations as
  matrix–column pairs.
- J. M. Perez-Mato et al., Annu. Rev. Mater. Res. 45, 217 (2015),
  DOI 10.1146/annurev-matsci-070214-021008, p. 220 and Table 1: the same rule
  for the moment, the same θ and the same order.
- Magnetic CIF dictionary, `_space_group_symop_magn_operation.xyz`: θ = ±1 as
  the last field, in a cell of BNS type.

## Consequences

- The orthohexagonal cell (a, a+2b, c) can't hold a 3-fold or 6-fold axis, and
  holds only some of the mirrors and 2-fold axes of a hexagonal lattice: the
  other W would have halves. Of the 24
  operations of 6/mmm, 8 stay integer there. The hexagonal cell is used
  instead.
- A group in the OG description is brought to the magnetic cell first. Read
  as it is, its translation by a whole cell with θ = −1 would become time
  reversal itself, which forbids every moment.
- R is a rotation, proper or improper: det(R) = det(W) = ±1, and lengths are
  kept.
- An operation that leaves a site in place restricts its moment to
  m = θ det(R) R m. A structure with another moment there doesn't have the
  symmetry of the group.
- h is a vector fixed to the crystal, so Q′ = R Q. For the 3-fold axis
  (−y, x−y, z), (1, 0, 0) goes to (−1, 1, 0); W h would be (0, 1, 0), of the
  same length but another direction. The wavevector of an excitation also
  changes sign with time and isn't covered here.
- Published moments are usually given along unit vectors parallel to a, b, c
  (magnetic CIF dictionary, `_atom_site_moment.crystalaxis`). With D
  the diagonal matrix of the lengths a, b, c, they become Cartesian by
  m_xyz = A D⁻¹ m, and transform with θ det(W) D W D⁻¹, not with W.
- Incommensurate structures have no such cell and aren't covered.
