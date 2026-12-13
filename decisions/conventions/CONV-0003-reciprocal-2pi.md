---
id: CONV-0003
title: 2π in the reciprocal basis
status: draft            # draft | accepted | superseded
owner: qespace_crystallography
supersedes:
superseded_by:
---

## Statement

The reciprocal basis b₁, b₂, b₃ is dual to the direct basis a₁, a₂, a₃. A
reciprocal-lattice vector with integer coordinates (h, k, l) is normal to the
lattice planes (hkl), and for a position with fractional coordinates
(u, v, w) its phase factor is exp(2πi(hu + kv + lw)), whatever the option
below.

OPEN: whether the reciprocal basis carries the 2π (Option 1) or not
(Option 2).

## Options

MS: check tables and decide

### Option 1: 2π in the basis, one wavevector Q

aᵢ·bⱼ = 2πδᵢⱼ. The wavevector Q = h b₁ + k b₂ + l b₃ is the wavevector
transfer of scattering, Q = k_f − k_i with |k| = 2π/λ, and the phase factor
is exp(iQ·r) = exp(2πi(hu + kv + lw)).

Consequences:
- One vector for one physical quantity. |Q| = 2π/d = 4π sin θ/λ. Dispersions
  ω(Q), structure factors and cross-sections downstream take Q as it is, as
  in the literature of inelastic neutron scattering (e.g. G. L. Squires,
  *Introduction to the Theory of Thermal Neutron Scattering*).
- The 2π of crystallography stands between the two coordinate systems, in
  Q·r = 2π(hu + kv + lw), and appears nowhere else.
- The reciprocal metric tensor is (2π)² times the inverse of the direct one;
  the reciprocal-cell volume is (2π)³/V.
- Reciprocal quantities from the International Tables, CIF files, DIALS or a
  Busing–Levy UB matrix (|b| = 1/d) are multiplied by 2π where they are read.
- The code does this at `e548372` (measured on a triclinic cell, 3.1, 4.7,
  5.3 Å; 81°, 97°, 113°: aᵢ·bⱼ/2π is the identity, |Q| = 2π/d, the
  reciprocal volume is (2π)³/V). No code changes.

### Option 2: no 2π in the basis, Q and k = 2πQ

aᵢ·bⱼ = δᵢⱼ, as in the International Tables. Q = h b₁ + k b₂ + l b₃ has
|Q| = 1/d = 2 sin θ/λ; the physical wavevector is k = 2πQ, so the phase
factor is exp(2πi Q·r) = exp(ik·r), and the scattering condition reads
k_f − k_i = 2πQ.

Consequences:
- The reciprocal basis, metric tensor and UB matrix are those of the
  International Tables, CIF files, DIALS and Busing–Levy (apart from the
  frame), and are read without conversion.
- Two vectors for one physical quantity. Every package that computes
  dynamics or cross-sections must say whether it takes Q or k, and convert;
  the inelastic-scattering literature writes them against the wavevector
  with the 2π, which is k here, not Q.
- The 2π returns in every relation with energies or scattering geometry:
  k_f − k_i = 2πQ, |k| = 2π/λ.
- Code change: the reciprocal basis, |Q|, the reciprocal volume and every
  function that takes or returns Q change by a factor 2π. A breaking change
  for packages built on this one.

### Recommendation

Option 1 (the advisor's): it keeps one wavevector, Q = k_f − k_i, for the
packages above this one, which all compute dynamics or scattering, and it
needs no code change. The cost, a factor 2π where crystallographic reciprocal
data are read, falls in one place.

## Rationale

The two options are the physics and the crystallographic definitions of the
reciprocal lattice. Both keep exp(2πi(hu + kv + lw)) for a lattice position;
they differ in where the 2π of the wavevector lives. Option 2 makes this
package agree with crystallographic sources; Option 1 with the scattering and
dynamics packages built on it.

References (chapter numbers of the International Tables from the advisor's
memory; OPEN: to check against the Tables):
- International Tables for Crystallography, Vol. B, Chapter 1.1,
  "Reciprocal space in crystallography" (U. Shmueli): the reciprocal basis
  defined without 2π, its metric tensor and volume (Option 2).
- International Tables for Crystallography, Vol. C, Chapter 1.1, "Crystal
  geometry": the relations between the direct and reciprocal lattice
  (Option 2).
- G. L. Squires, *Introduction to the Theory of Thermal Neutron Scattering*
  (Cambridge University Press): the reciprocal lattice with 2π and the
  scattering vector of neutron scattering (Option 1).

OPEN: the sign of the scattering vector, k_f − k_i or k_i − k_f, differs
between texts; the options above write k_f − k_i only to show where the 2π
goes. It belongs to the scattering packages, not to this CONV.

## Consequences

Downstream packages use the reciprocal basis and Q of the chosen option and
convert any other where it enters.

The test of this CONV checks, on a triclinic cell, aᵢ·bⱼ = 2πδᵢⱼ (Option 1)
or δᵢⱼ (Option 2); Q·r for a general (h, k, l) and (u, v, w); |Q| against
d; and the reciprocal-cell volume.
