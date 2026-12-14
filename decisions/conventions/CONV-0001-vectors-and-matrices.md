---
id: CONV-0001
title: Vectors and matrices of vectors
status: draft            # draft | accepted | superseded
owner: qespace_crystallography
supersedes:
superseded_by:
---

## Statement

In formulas a vector is a column, v, and vᵀ is a row. The matrix element
M_ij has i the row and j the column.

A matrix built from a set of vectors holds them as columns: M_ij is
component i of vector j. A vector with components c in the basis M is

    x = M c.

A rotation R turns the vector and leaves the frame in place:

    x′ = R x.

## Rationale

Physics texts write vectors as columns, so every change of basis reads
x = M c. Adapted from qespace_cft:CONV-0002.

Alternatives:
- The International Tables write the coordinates (x, y, z) as a column and the
  indices (h, k, l) as a row (Vol. A, 2016, list of symbols). Here both are
  columns.
- A rotation can be read as turning the frame instead; the components of a
  fixed vector then change with Rᵀ.

## Consequences

- The metric tensor of a basis M, with its vectors in Cartesian components, is
  Mᵀ M.
- Two bases with mᵢ·nⱼ = k δᵢⱼ satisfy Nᵀ M = k 1.
- A change of the cell is M′ = M P: column j of P holds the new vector j in
  terms of the old ones. The components change with P⁻¹.
- Turning a crystal by R turns its basis vectors: M′ = R M. The components c
  and the metric tensor stay the same.
