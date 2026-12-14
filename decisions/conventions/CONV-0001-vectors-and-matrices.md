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
- The International Tables write the direct basis as a row (a, b, c) with
  the coordinates as a column, and the reciprocal basis as a column with
  the Miller indices as a row (Vol. A, Chapter 1.5; Vol. B, Chapter 1.1;
  OPEN: chapters to be checked by the maintainer).
- A rotation can be read as turning the frame instead; the components of a
  fixed vector then change with Rᵀ.

## Consequences

- The metric tensor of a basis M is Mᵀ M.
- Two bases with mᵢ·nⱼ = k δᵢⱼ satisfy Nᵀ M = k 1. In the notation of the
  International Tables the same relation has no transpose.
- Turning a crystal by R turns its basis vectors: M′ = R M. The components c
  and the metric tensor stay the same.
