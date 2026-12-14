---
id: CONV-0003
title: 2π in the reciprocal basis
status: draft            # draft | accepted | superseded
owner: qespace_crystallography
supersedes:
superseded_by:
---

## Statement

The reciprocal basis carries the 2π:

    a·a* = b·b* = c·c* = 2π,    a·b* = a·c* = ... = 0.

A reciprocal-space vector with the coordinates (h, k, l) is

    Q = h a* + k b* + l c*.

(h, k, l) never carry the 2π.

## Rationale

Q is then the wavevector that scattering and dynamics use, with no factor
to remember between the two. The maintainer's choice (2026-12-13), the same
as instrument:CONV-0002.

Alternative: a·a* = 1, the crystallographic definition (International
Tables, Vol. B, Section 1.1.2), also used by Busing and Levy for their B
matrix. There |Q| = 1/d, and the wavevector is 2πQ.

## Consequences

- For a position r = u a + v b + w c, Q·r = 2π(hu + kv + lw). The phase
  factor of crystallography, exp[2πi(hu + kv + lw)], is exp(iQ·r).
- |Q| = 2π/d, with d the spacing of the planes (hkl). (h, k, l) need not be
  integers: any point of reciprocal space has them.
- In the literature on magnetic structures k·r often counts periods, with the
  phase exp(2πi k·r), because a·a* = 1 there. Here the same phase is
  exp(i k·r), and the coordinates of k are the same.
- The volume of the reciprocal cell is (2π)³/V.
- A reciprocal basis or a UB matrix from a source with a·a* = 1 is smaller
  by 2π; its (h, k, l) are the same.
- The sign of Q for a scattering event isn't set here: a crystal knows no
  beam.
