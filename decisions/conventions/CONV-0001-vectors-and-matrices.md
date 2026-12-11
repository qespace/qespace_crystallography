---
id: CONV-0001
title: Vectors and matrices of vectors
status: draft            # draft | accepted | superseded
owner: qespace_crystallography
supersedes:
superseded_by:
---

## Statement

In formulas a vector is a column, v, and vᵀ is a row. A matrix element M_ij
has i the row and j the column.

A matrix built from a set of vectors (a basis, eigenvectors) holds them as
columns: its element (i, j) is Cartesian component i of vector j. A vector
with components c in the basis M is x = M c. Two bases M and N with
mᵢ·nⱼ ∝ δᵢⱼ (dual bases) satisfy Nᵀ M ∝ 1. The metric tensor of a basis M is
Mᵀ M. A rotation R of the Cartesian frame acts from the left on vectors and
on basis matrices alike: x′ = R x, M′ = R M.

## Rationale

Adapted from qespace_cft:CONV-0002 (accepted there), which the maintainer
wants to hold for the whole suite; this CONV states it for this package. The
lattice code at `e548372` already follows it, measured on a triclinic cell
(3.1, 4.7, 5.3 Å; 81°, 97°, 113°): the matrix of the direct basis holds the
basis vectors as columns, fractional coordinates are mapped to Cartesian
ones by multiplying from the left, the matrix of the reciprocal basis
satisfies Nᵀ M ∝ 1 with it, and the metric tensors are Mᵀ M and Nᵀ N.

Physics texts write vectors as columns, so every change of basis reads
x = M c. The International Tables use a mixed notation instead: the direct
basis is a row (a, b, c) with the coordinates as a column, and the reciprocal
basis is a column (a*, b*, c*)ᵀ with the Miller indices as a row. There the
direct basis vectors are stacked as columns and the reciprocal ones as rows,
and the duality reads N M ∝ 1. Here both bases are stacked as columns, the
Miller indices are a column too, and the duality reads Nᵀ M ∝ 1.

References for the notation of the International Tables (chapter numbers
from the advisor's memory; OPEN: to check against the Tables):
- International Tables for Crystallography, Vol. A (6th ed., 2016),
  Chapter 1.5, "Transformations of coordinate systems" (Chapter 5.1 in the
  5th ed.): the basis as a row, coordinates as a column, transformation
  matrices.
- International Tables for Crystallography, Vol. B, Chapter 1.1,
  "Reciprocal space in crystallography" (U. Shmueli): the dual basis and the
  metric tensors.

A basis matrix is both a set of vectors and a map (components to
Cartesian). This CONV takes the reading of the map, so formulas read as in
physics texts. How arrays store matrices and stacks of vectors is design,
for an ADR.

## Consequences

Every formula with a change of basis in this package and in the packages
built on it is written by this CONV. Data in the notation of the
International Tables need one transpose, of the reciprocal basis, where they
are read.

The test of this CONV checks, for the direct and reciprocal bases of a
triclinic cell: the columns of the direct basis matrix have lengths a, b, c
and angles α, β, γ; x = M c for a general c; Nᵀ M is proportional to the
identity; the metric tensors are Mᵀ M and Nᵀ N; and after a rotation R of the
frame, R M and R N are again dual and the metric tensors are unchanged.
