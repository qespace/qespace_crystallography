---
id: CONV-0003
title: 2π in the reciprocal basis
status: draft            # draft | accepted | superseded
owner: qespace_crystallography
supersedes:
superseded_by:
---

## Statement

The reciprocal basis b₁, b₂, b₃ is defined from the direct basis a₁, a₂, a₃
by aᵢ·bⱼ = 2πδᵢⱼ. A wavevector with reciprocal-lattice coordinates (h, k, l)
is Q = h b₁ + k b₂ + l b₃, so for a position with fractional coordinates
(u, v, w), Q·r = 2π(hu + kv + lw), and the phase factor is
exp(iQ·r) = exp(2πi(hu + kv + lw)). Consequently |Q| = 2π/d_hkl, and the
volume of the reciprocal cell is (2π)³/V.

## Rationale

This is what the code does at `e548372`, measured on a triclinic cell
(3.1, 4.7, 5.3 Å; 81°, 97°, 113°): aᵢ·bⱼ/2π is the identity to machine
precision, Q·r = 2π(h·u) for a general (h, k, l) and (u, v, w),
|Q| = 2π/d, and the reciprocal volume equals (2π)³/V (3.5410 Å⁻³ for
V = 70.050 Å³).

The physics convention (with 2π) makes Q the wavevector transfer measured in
scattering, so energies and dispersions downstream take Q directly. The
alternative is the crystallographic convention aᵢ·bⱼ = δᵢⱼ, used in
structure crystallography and CIF files, where |b| = 1/d.

## Consequences

Downstream packages receive Q in Å⁻¹ including 2π, and must not multiply by 2π
again. Values from sources in the crystallographic convention (|b| = 1/d) are
multiplied by 2π when they enter.

The test of this CONV checks, on a triclinic cell, aᵢ·bⱼ = 2πδᵢⱼ,
Q·r = 2π(hu + kv + lw), |Q| = 2π/d and the reciprocal volume (2π)³/V.
