---
id: CONV-0004
title: Cartesian frame of the crystal and the lab
status: draft            # draft | accepted | superseded
owner: qespace_crystallography
supersedes:
superseded_by:
---

## Statement

Every crystal carries one right-handed Cartesian frame (x, y, z), shared by
direct and reciprocal space: a ∥ +x, b in the xy plane with b·y > 0, and c
completing the frame with c·z > 0. Then c* ∥ +z. Positions r and wavevectors
Q are written in this frame unless a lab frame is named.

An oriented crystal adds a lab frame, related to the crystal frame by a
proper rotation U: v_lab = U v_crystal, for direct and reciprocal vectors
alike. With B the map from (h, k, l) to Q in the crystal frame (CONV-0003),
Q_lab = U B (h, k, l).

OPEN: the rule that fixes U from two reflections. The docs say h₁ ∥ +x and
h₂ in the xy plane; the code puts h₁ along +x, but not h₂ in the xy plane
(`AUDIT.md` A9). The handedness of the y axis in that rule is also unstated.

OPEN: the rule that fixes U from one reflection (it is put along +z; what
fixes x is not stated).

## Rationale

This is what the code does at `e548372`, measured on a triclinic cell
(3.1, 4.7, 5.3 Å; 81°, 97°, 113°): the direct basis vectors have lengths
a, b, c and the angles α, β, γ; a lies along +x, b has no z component and a
positive y component, c has a positive z component, the frame is
right-handed (det = V > 0), and c* lies along +z. U is orthonormal with
det U = +1, and U B equals the stored UB.

The docstrings of the lattice classes state a different frame, a ∥ x and
b* ∥ y (`AUDIT.md` A8); the code does not follow it (b* is not along y).

Alternatives:
1. a ∥ x, b in xy (this CONV): the direct basis matrix is upper triangular,
   which suits models built in direct space.
2. a* ∥ x, b* in xy: the reciprocal basis matrix is upper triangular, the
   convention of W. R. Busing and H. A. Levy, Acta Cryst. 22, 457 (1967),
   DOI 10.1107/S0365110X67000970, common for UB matrices from
   diffractometers.
3. a ∥ x, b* ∥ y, as the docstrings say.

## Consequences

Downstream packages that exchange Cartesian vectors (moments, exchange
tensors, Q in Cartesian components) with this package use this frame, or
convert explicitly. A UB matrix from diffractometer software in the
Busing–Levy convention (and without 2π, CONV-0003) is not this package's UB
without conversion.

The test of this CONV checks, on a triclinic cell, the direction statements
above (a ∥ +x, b·z = 0, b·y > 0, c·z > 0, c* ∥ +z, det > 0), and that a
proper rotation U gives Q_lab = U Q_crystal for a general (h, k, l).
