---
id: CONV-0004
title: Cartesian frame of the crystal and the lab
status: draft            # draft | accepted | superseded
owner: qespace_crystallography
supersedes:
superseded_by:
---

## Statement

Every crystal carries one right-handed Cartesian frame (x, y, z), shared by
direct and reciprocal space. Positions, magnetic moments and wavevectors are
written in this frame unless a lab frame is named.

OPEN: how the frame is attached to the lattice: Option 1 or Option 2 below.
MS: see tables and decide

An oriented crystal adds a lab frame, related to the crystal frame by a
proper rotation U: v_lab = U v_crystal, for direct and reciprocal vectors
alike, so a wavevector with reciprocal-lattice coordinates (h, k, l) is
Q_lab = U B (h, k, l)ᵀ, with B the matrix of the reciprocal basis vectors
in the crystal frame.

OPEN: the rule that fixes U from two reflections h₁, h₂ (the docs say
h₁ ∥ +x and h₂ in the xy plane; the code does not put h₂ in the xy plane,
`AUDIT.md` A9), and from one reflection (put along +z; what fixes x is not
stated).

## Options

### Option 1: a ∥ x, b in xy (PDB, cctbx, DIALS orthogonalisation)

a ∥ +x; b in the xy plane with b·y > 0; c with c·z > 0. Then c* ∥ +z. The
direct basis matrix is upper triangular, the reciprocal one lower
triangular.

Consequences:
- The frame of the PDB convention, used by cctbx and by DIALS for its
  orthogonalisation matrices (DIALS documentation, "Conventions",
  https://dials.github.io/documentation/conventions.html). On a triclinic
  cell (3.1, 4.7, 5.3 Å; 81°, 97°, 113°) the direct basis matrix of the code
  equals the DIALS real-space orthogonalisation matrix O, and the reciprocal
  one equals 2π times the DIALS B, to machine precision.
- Natural for models built in direct space: a lies along x, the ab plane is
  the xy plane, so moments and bonds in layered structures read simply.
- A UB matrix from software in the Busing–Levy frame (Option 2) needs a
  rotation between the two crystal frames where it is read. DIALS names the
  product UB "A"; here A is the direct basis matrix, so the name differs at
  that boundary only.
- The code does this at `e548372`, measured on the triclinic cell above:
  a ∥ +x, b has no z component and a positive y component, c has a positive
  z component, det > 0, c* ∥ +z. No code changes.

### Option 2: a* ∥ x, b* in xy (Busing–Levy)

a* ∥ +x; b* in the xy plane with b*·y > 0; then c ∥ +z. The reciprocal basis
matrix is upper triangular, the direct one lower triangular. W. R. Busing
and H. A. Levy, Acta Cryst. 22, 457 (1967), DOI 10.1107/S0365110X67000970.

Consequences:
- The frame of the UB matrix of Busing and Levy, common for four-circle
  diffractometers: their UB is read without a rotation (still with the factor
  of the reciprocal-basis convention, 2π or not).
- Natural for reciprocal space: a* along x, the a*b* plane is the xy plane,
  so scattering planes of the form (h k 0) lie in xy.
- Data from PDB, cctbx or DIALS orthogonalisation (Option 1) need a rotation
  where they are read.
- Code change: the direct and reciprocal basis matrices rotate, and with them
  every Cartesian output: positions, wavevectors, and magnetic moments given
  in xyz, which change meaning for every stored magnetic structure. A breaking
  change for packages built on this one.

### Recommendation

Option 1 (the advisor's): it is what the code does, it matches the
orthogonalisation of PDB, cctbx and DIALS, and Cartesian moments keep their
meaning. A Busing–Levy UB is rotated once where it is read.

The docstrings of the lattice classes state a third frame, a ∥ x and b* ∥ y,
which the code does not use (`AUDIT.md` A8); it is not an option here.

## Rationale

As far as the advisor recalls, the International Tables list several
orthogonalisation choices rather than fixing one Cartesian frame for general
use (OPEN: not checked against the Tables); packages choose one, and data
cross the boundary with a rotation.

References (chapter numbers of the International Tables from the advisor's
memory; OPEN: to check against the Tables):
- International Tables for Crystallography, Vol. B, Chapter 1.1,
  "Reciprocal space in crystallography" (U. Shmueli): Cartesian
  (orthonormal) frames attached to a lattice.
- International Tables for Crystallography, Vol. B, the chapter on
  molecular modelling and graphics, and Vol. F (macromolecular
  crystallography): orthogonalisation choices, the PDB one (Option 1)
  among them. The advisor is least sure of these chapters.
- W. R. Busing and H. A. Levy, Acta Cryst. 22, 457 (1967),
  DOI 10.1107/S0365110X67000970 (Option 2).
- DIALS documentation, "Conventions",
  https://dials.github.io/documentation/conventions.html: the
  orthogonalisation matrices of Option 1 and the UB of DIALS. The choice
matters for anything given in Cartesian components: moments, exchange
tensors, Q in Cartesian components, UB matrices.

## Consequences

Downstream packages that exchange Cartesian vectors with this package use
this frame, or convert explicitly where they read.

The test of this CONV checks, on a triclinic cell, the direction statements
of the chosen option (which axis lies along x, which plane is xy, the signs
of the y and z components, det > 0), and that a proper rotation U gives
Q_lab = U Q_crystal for a general (h, k, l).
