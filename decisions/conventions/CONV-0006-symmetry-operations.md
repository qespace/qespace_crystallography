---
id: CONV-0006
title: Symmetry operations and time reversal
status: draft            # draft | accepted | superseded
owner: qespace_crystallography
supersedes:
superseded_by:
---

## Statement

A symmetry operation of a magnetic space group is g = ({W|w}, θ). W is an
integer matrix and w a translation, both in fractional coordinates of the
direct lattice; θ = −1 if the operation reverses time, θ = +1 if it doesn't.
W, w and the coordinates refer to the same basis and origin.

R = A W A⁻¹ is the rotation part in Cartesian components, with A the matrix
of the direct basis vectors. The operation acts on

- a position: r′ = W r + w, in fractional coordinates;
- a magnetic moment: m′ = θ det(R) R m, in Cartesian components;
- a reciprocal-space vector: h′ = W⁻ᵀ h, with h = (h, k, l)ᵀ.

Operations compose from right to left, (g₁g₂)(r) = g₁(g₂(r)):

    {W₁|w₁}{W₂|w₂} = {W₁W₂ | W₁w₂ + w₁},    θ = θ₁θ₂.

m is the magnetic moment, not the spin or the angular momentum.

## Rationale

The magnetic moment is an axial vector that changes sign with time: a proper
rotation turns it, inversion leaves it, time reversal reverses it. θ = ±1 is
the notation of the Bilbao Crystallographic Server and of magnetic CIF files.

Alternatives: a prime for time reversal (2′), with the same content;
composition from left to right; operations that move the frame instead of the
crystal, which swaps g and g⁻¹.

References (from the advisor's memory; OPEN: to be checked by the maintainer):
- International Tables, Vol. A (2016), Chapter 1.2: symmetry operations as
  matrix–column pairs.
- J. M. Perez-Mato et al., Annu. Rev. Mater. Res. 45, 217 (2015),
  DOI 10.1146/annurev-matsci-070214-021008: magnetic symmetry and the
  transformation of moments.

## Consequences

- A translation combined with θ = −1 reverses the moment and leaves its axis.
- det(R) = det(W) = ±1.
- h′ = W h is wrong in general: in a hexagonal lattice it gives another
  reflection. With W⁻ᵀ, Q′ = R Q, so |Q| and, for a rotated position, Q·r
  are kept.
- In components along a, b, c the moment transforms as θ det(W) W. The same W
  applied to Cartesian components is wrong unless the axes are orthogonal
  and of equal length where W mixes them.
- Spin and angular momentum transform as m does, whatever their sign against
  it.
