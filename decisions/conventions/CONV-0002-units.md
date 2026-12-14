---
id: CONV-0002
title: Units
status: draft            # draft | accepted | superseded
owner: qespace_crystallography
supersedes:
superseded_by:
---

## Statement

| Quantity | Unit |
|---|---|
| lengths: lattice parameters a, b, c, Cartesian positions, d-spacings, wavelengths | Å |
| reciprocal lengths: reciprocal lattice vectors, Q | Å⁻¹ |
| volumes of the direct and of the reciprocal cell | Å³, Å⁻³ |
| every angle | degree |
| magnetic moment | μ_B |
| fractional coordinates (u, v, w), translations in them, and (h, k, l) | none |

The lattice parameter α is the angle between b and c, β between a and c,
γ between a and b.

## Rationale

Structure papers and CIF files give lattice parameters in Å and degrees,
and magnetic structures in μ_B. One unit for every angle leaves no doubt
about a result.

Alternatives: nm; radians, or radians for calculated angles only.

## Consequences

- An angle in a formula that needs radians, such as a phase or the argument
  of a series, is converted there.
