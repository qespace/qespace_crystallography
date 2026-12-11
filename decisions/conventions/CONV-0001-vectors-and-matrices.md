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

A matrix built from a set of vectors holds them as columns: its element
(i, j) is Cartesian component i of vector j. So the direct basis matrix A has
the columns a, b, c, and the reciprocal basis matrix B the columns a*, b*,
c*. A position with fractional coordinates u = (u, v, w)ᵀ is r = A u; a
wavevector with reciprocal-lattice coordinates h = (h, k, l)ᵀ is Q = B h.
The two bases are dual, aᵢ·bⱼ ∝ δᵢⱼ, which reads Bᵀ A ∝ 1. The metric
tensors are G = Aᵀ A and G* = Bᵀ B. A rotation R of the Cartesian frame acts
from the left on vectors and on basis matrices alike: r′ = R r, A′ = R A,
B′ = R B.

## Rationale

Adapted from qespace_cft:CONV-0002 (accepted there), which the maintainer
wants to hold for the whole suite; this CONV states it for lattices. The code
already follows it at `e548372`, measured on a triclinic cell (3.1, 4.7,
5.3 Å; 81°, 97°, 113°): the columns of A have the lengths a, b, c and the
angles α, β, γ between them; r = A u and Q = B h; Aᵀ B is proportional to
the identity; G = Aᵀ A and G* = Bᵀ B.

Physics texts write vectors as columns, so every change of basis reads
x = A c. The International Tables use a mixed notation instead: the direct
basis is a row (a, b, c) with the coordinates as a column, and the reciprocal
basis is a column with the Miller indices as a row. There the direct basis
vectors are stacked as columns and the reciprocal ones as rows, and the
duality reads B A ∝ 1. Here both bases are stacked as columns, the Miller
indices are a column too, and the duality reads Bᵀ A ∝ 1.

A lattice matrix is both a set of vectors and a map (fractional to
Cartesian). This CONV takes the reading of the map, so formulas read as in
physics texts. How arrays store matrices and stacks of vectors is design, for
an ADR.

## Consequences

Every formula with a change of basis in this package and in the packages
built on it is written by this CONV. Data in the notation of the
International Tables need one transpose, of the reciprocal basis, where they
are read.

The test of this CONV checks, on a triclinic cell: the columns of A have
lengths a, b, c and angles α, β, γ; r = A u for a general u; Bᵀ A is
proportional to the identity; G = Aᵀ A, G* = Bᵀ B; and after a rotation R of
the frame, R A and R B are again dual and G is unchanged.
