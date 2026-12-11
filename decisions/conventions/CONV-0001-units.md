---
id: CONV-0001
title: Units of lattice and scattering quantities
status: draft            # draft | accepted | superseded
owner: qespace_crystallography
supersedes:
superseded_by:
---

## Statement

Lengths are in ångström (Å): lattice constants a, b, c, direct-space
Cartesian coordinates, d-spacings and wavelengths. The lattice angles α
(between b and c), β (between a and c) and γ (between a and b) are given in
degrees. Reciprocal-space Cartesian components and |Q| are in Å⁻¹, with the
2π of CONV-0002. Cell volumes are in Å³, reciprocal-cell volumes in Å⁻³.
Scattering angles 2θ and angles between planes are returned in radians.

OPEN: angles are given in degrees but returned in radians; keep both, or one
unit for angles everywhere?

OPEN: the unit of magnetic moments (μ_B is assumed in places, not stated).

## Rationale

This is what the code does at `e548372`, measured on a triclinic cell
(3.1, 4.7, 5.3 Å; 81°, 97°, 113°): the lengths of the direct basis are the
given a, b, c and the angles between them the given α, β, γ in degrees;
|Q| = 2π/d in Å⁻¹; 2θ = 2 arcsin(λ|Q|/4π) is returned in radians. That
angles between planes are in radians is documented, not measured.

Å and degrees are what structure papers, CIF files and the International
Tables use, so values can be copied without conversion. Alternatives: nm
(SI), or radians throughout.

## Consequences

Downstream packages pass lattice parameters in Å and degrees and receive Q in
Å⁻¹ including 2π (CONV-0002). They must not assume that an angle returned is
in degrees.

The test of this CONV checks, on a cubic cell with a = 4 Å: d(100) = 4 Å,
|Q(100)| = 2π/4 Å⁻¹, and 2θ(100) at λ = 1.5 Å equal to
2 arcsin(1.5/8) in radians.
