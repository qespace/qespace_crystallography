---
id: CONV-0002
title: Units
status: draft            # draft | accepted | superseded
owner: qespace_crystallography
supersedes:
superseded_by:
---

## Statement

Lengths are in ångström (Å): the lattice parameters a, b, c, direct-space
Cartesian coordinates, d-spacings and wavelengths. Reciprocal lengths, that
is reciprocal-space Cartesian components and |Q|, are in Å⁻¹. Cell volumes
are in Å³, reciprocal-cell volumes in Å⁻³. Every angle is in degrees, given
or returned: the lattice parameters α (between b and c), β (between a and c)
and γ (between a and b), scattering angles 2θ, angles between planes and
rotation angles. Magnetic moments are in Bohr magnetons, μ_B.

## Rationale

Å and degrees are what structure papers, CIF files and the International
Tables use, so values are copied without conversion; one unit for every
angle leaves no doubt about what a function returns. μ_B is the unit in
which magnetic structures are reported. Alternatives: nm (SI); radians
throughout.

The code at `e548372` takes the lattice parameters in Å and degrees, and
returns |Q| in Å⁻¹, measured on a triclinic cell (3.1, 4.7, 5.3 Å; 81°,
97°, 113°). It returns 2θ in radians (measured) and angles between planes
in radians (documented), against this CONV (`AUDIT.md` A10). The unit of
magnetic moments is not stated in the code.

Whether reciprocal lengths carry a factor 2π is not a matter of units; it is
left to the convention on the reciprocal basis.

## Consequences

Downstream packages pass lengths in Å, angles in degrees and moments in μ_B,
and receive the same. An angle in radians is converted where it enters or
leaves.

The test of this CONV checks, on a cubic cell with a = 4 Å: d(100) = 4 Å; the
lattice angles read back as 90; 2θ(100) at λ = 1.5 Å, returned in degrees,
equals 2 arcsin(1.5/8) converted to degrees; a moment given in μ_B reads
back unchanged.
