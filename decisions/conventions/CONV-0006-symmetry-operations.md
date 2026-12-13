---
id: CONV-0006
title: Symmetry operations and time reversal
status: draft            # draft | accepted | superseded
owner: qespace_crystallography
supersedes:
superseded_by:
---

## Statement

A symmetry operation of a magnetic space group is g = ({W|w}, θ): W is an
integer matrix and w a translation, both acting on fractional coordinates,
and θ is time reversal with θ = +1 if the operation does not reverse time, 
θ = −1 if it does. Thetranslation w is reduced to [0, 1) in each coordinate.

- A position transforms as r′ = W r + w.
MS: the following two do not carry physics. I think third one should be here.
- A polar vector v (e.g. an electric dipole) transforms as v′ = W v,
  unaffected by θ.
- An axial vector m (e.g. a magnetic moment) transforms as
  m′ = θ det(W) W m: proper rotations rotate it, inversion leaves it, time
  reversal reverses it.
- Magnetic moment transforms as 

W acts on components along the direct basis vectors; vectors in Cartesian
components transform with the Cartesian form of the same rotation, R, in
place of W.

Operations compose from right to left, (g₁g₂)(r) = g₁(g₂(r)):
{W₁|w₁}{W₂|w₂} = {W₁W₂ | W₁w₂ + w₁}, with θ = θ₁θ₂.

An operation is written in the coordinate-triplet notation of the
International Tables with time reversal as a fourth field, as the Bilbao
Crystallographic Server does: `-y+1/3, x-y+2/3, z+1/6, +1`.

## Rationale

This is what the code does at `e548372`, measured through the public
operations:
- `x+3/2, y-1/4, -z, -1` reads back as `x+1/2, y+3/4, -z, -1`: the
  translation is reduced to [0, 1).
- On the vector (1, 2, 3) inversion leaves the axial vector and reverses the
  polar one; time reversal alone reverses the axial vector and leaves the
  polar one; the mirror `-x, y, z` gives (1, −2, −3) on the axial vector,
  θ det(W) W m.
- `-y, x-y, z+1/3, +1` composed with `y, x, -z+1/2, -1` acts on
  (0.1, 0.2, 0.3) as the first after the second, and the product has θ = −1;
  the order matters for these two (the other order gives a different
  position).

The coordinate-triplet notation is that of the International Tables; the
fourth field for time reversal, with +1 meaning no reversal, that of the
Bilbao Crystallographic Server and of magnetic CIF files. The alternative
notation marks time reversal with a prime on the operation (e.g. 2′); it
carries the same information.

The integer W acts on fractional components; vectors in Cartesian
components need R = M W M⁻¹, with M the matrix of the direct basis. The code
symmetrises Cartesian moments of atoms this way, but its operations, used on
their own, apply W to any vector they are given (`AUDIT.md` A11).

References (chapter numbers of the International Tables from the advisor's
memory; OPEN: to check):
- International Tables for Crystallography, Vol. A (6th ed., 2016),
  Chapter 1.2, on crystallographic symmetry operations and their matrix and
  coordinate-triplet representation.
- M. I. Aroyo et al., Z. Kristallogr. 221, 15 (2006),
  DOI 10.1524/zkri.2006.221.1.15: the Bilbao Crystallographic Server.
- J. M. Perez-Mato et al., Annu. Rev. Mater. Res. 45, 217 (2015),
  DOI 10.1146/annurev-matsci-070214-021008: magnetic symmetry, the
  transformation of moments and the notation with time reversal ±1.

## Consequences

Downstream packages that apply operations to vectors say whether the vector
is polar or axial, and in which components it is given.

The test of this CONV checks: the reduction of the translation; r′ = W r + w;
the action on axial and polar vectors of inversion, time reversal, a mirror
and a rotation; and the order of composition with two operations that do not
commute, including the product of θ.
