---
id: CONV-0005
title: Orientation of a mounted crystal, U and UB
status: draft            # draft | accepted | superseded
owner: qespace_crystallography
supersedes:
superseded_by:
---

## Statement

A mounted crystal adds a right-handed Cartesian frame fixed to the sample.
The orientation U is a proper rotation that turns components in the crystal
frame into components in the sample frame, for direct and reciprocal vectors
alike:

    v_sample = U v_xyz,    Q_sample = U B (h, k, l)ᵀ,

with B the matrix of the reciprocal basis vectors in the crystal frame.

Two reciprocal-lattice vectors o₁ and o₂, not parallel, fix U:

- B o₁ turns to +x;
- B o₂ turns into the xy plane, with y > 0.

Their cross product is then along +z.

## Rationale

Two reflections in the scattering plane are what is known when a crystal is
mounted, and z is then the normal of that plane (maintainer, 2026-12-14). The
sample frame and the rule for o₁ and o₂ follow research:CONV-0003. Without
y > 0 two orientations would fit.

Alternatives:
- o₁ along −x, z unchanged, so that o₂ has y < 0: a practical choice when a
  sample is mounted on a triple-axis spectrometer (maintainer, 2026-12-14).
  It is the frame above turned by 180° about z.
- The U of Busing and Levy (1967, DOI 10.1107/S0365110X67000970) is found from
  the measured angles of two reflections, in the frame of the innermost axis
  of the diffractometer.

## Consequences

- For the same a, b, c, UB doesn't depend on how the crystal frame is attached
  to them. Only B and U do. Another choice of a, b, c changes UB and (h, k, l)
  together, and Q_sample stays the same.
- Only the directions of o₁ and o₂ matter, not their lengths. Reversing o₂
  turns the crystal by 180° about x.
- The mounting with o₁ along −x is reached with the same rule by giving −o₁
  and −o₂. Giving −o₁ with o₂ also turns z over.
- (UB)ᵀ UB = (2π)² G⁻¹, with G the metric tensor of the direct lattice, and
  det UB > 0.
- The sample frame isn't the lab frame: the rotation of the sample on the
  instrument comes after U and isn't set here.
- One reflection alone doesn't fix U: a rotation about it stays free.
