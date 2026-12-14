# What qespace_instrument needs from crystallography

A report for the agent that develops `qespace_crystallography`, handed over by the
maintainer. It can be read without this repository. It says what
`qespace_instrument` uses of crystallography today, and what it would need to drop
its own copy. These are wishes: names, signatures and structure are yours to
decide.

Written 2026-12-14 at `34e1f7f` (branch `fix/sample-angle`). *Run* means executed
that day with Python 3.14, numpy 2.5.5 and scipy 1.18.1; *read* means seen in the
code. `qespace_crystallography` itself was not looked at, so some of this may exist
there already.

## 1. In short

- The package calculates angles and resolution of neutron spectrometers. It needs
  a **lattice**, **|Q|** of points (h, k, l), and the matrix **UB** of a mounted
  crystal. Nothing else of crystallography is used by the code that works.
- It carries its own classes for this, `Lattice` and `Sample` in
  `qespace_instrument/crystal/`, inherited from neutronpy. Nothing new is built on
  them; they go once `qespace_crystallography` is a dependency.
- It needs no space groups, atoms, structure factors, form factors or file formats
  such as CIF.

## 2. What is used today

### By the working code (run: calls traced)

| Used | Where | What for |
|---|---|---|
| \|Q\| of (h, k, l), in Å⁻¹ | `get_angles`, `calc_resolution_HKLE` | scattering triangle, resolution |
| UB | `calc_resolution_HKLE` | resolution matrix from the Q frame to (h, k, l) |
| direction of (h, k, l) in the scattering plane, from UB | `get_angles`, `calc_resolution_HKLE` | the sample angle A3; turning the resolution matrix |
| is (h, k, l) in the scattering plane, from UB | `get_angles` | points out of it get `nan` |

Both triple-axis and CAMEA spectrometers use these. The convolutions with a model
S(Q, ω) ask for them once for the points of a scan, not for each Monte Carlo
sample, so speed isn't critical.

Users also set lattice parameters and orientation vectors on an existing sample,
and expect UB to follow.

### By code that doesn't work yet (read)

The time-of-flight class and the plots use UB, the orientation vectors and the
lattice parameters. They also call things the sample doesn't have, e.g. `get_phi`,
`get_q`, `get_two_theta`. They will be rewritten and are no guide for an API.

### Not used anywhere in the package (read)

The real-space lengths and products (`get_R`, `get_R1R2`), UA (real-space vectors in
the sample frame), the volumes, `lattice_type`, `get_dspacing`, and the table of
space groups in `database/symmetry.json`.

## 3. What the package needs

**N1. A lattice** from a, b, c in Å and α, β, γ in degrees, any of the seven
crystal systems.

**N2. |Q|** in Å⁻¹ for an array of points (h, k, l), not only integers.

**N3. UB from two reciprocal-lattice vectors** o₁ and o₂, not necessarily
perpendicular, in any lattice. The rule is in section 4.

**N4. The Cartesian components** of points (h, k, l) through UB. The
direction in the plane and the test for the plane follow from them.

**N5. Arrays.** The last axis is (h, k, l), any number of axes before it, and a
single point of shape `(3,)` gives a scalar or one vector.

**N6. Consistency.** After a change of the lattice or of o₁ and o₂, UB is never the
old one. Immutable objects would do as well, if making a changed copy is easy.

**N7. Clear errors** for a lattice that can't exist and for o₁ and o₂ that are
parallel or zero. Never a plausible number, and never a silent `nan`.

**N8. Light to install and import.** The core of `qespace_instrument` installs with
Python 3.10, numpy 1.21.3 and newer; floors above these would raise its own.
Importing prints nothing and reads no table. The licence has to be compatible with
GPL-2.0-only, the licence of the package.

### Later, not now

- Points out of the scattering plane: CAMEA and time-of-flight detectors see them.
  UB already covers them; the instrument side has no convention yet.
- The way back, from a Cartesian Q in the sample frame to (h, k, l), for converting
  measured angles. UB has to be invertible and well conditioned; no more.
- d-spacings of monochromator crystals, e.g. PG(002). They are a small table in
  `database/dspacings.json`, without sources. Who owns them is open (Q3).

## 4. Conventions it has to fit

Accepted in `qespace_instrument`; the maintainer can hand over the texts.

1. **2π** (`instrument:CONV-0002`): a·a* = 2π. Q = h a* + k b* + l c*, so
   |Q| = 2π/d. The 2π is in the reciprocal lattice vectors, never in (h, k, l).
2. **UB** (`instrument:CONV-0004`): Q_sample = UB (h, k, l)ᵀ, in Å⁻¹. UB puts o₁ on
   +x, and o₂ in the xy plane with y > 0, so o₁ × o₂ is along +z. The frame is
   Cartesian and right-handed.
3. **Direction of (h, k, l)** (`instrument:CONV-0004`): φ = atan2(Q_y, Q_x), from o₁,
   positive towards o₂.
4. **The axes of B are free.** How a Cartesian frame is attached to the lattice
   changes B and U, not UB. `qespace_instrument` depends on UB only.

## 5. What stays in qespace_instrument

- The lab frame, the sample table, the angles A1 to A6 and the scattering senses.
- Which points the instrument reaches, and what is returned for the others.
- The resolution and its frames.
- Mosaic, size and shape of the sample. Today they sit in the same class as the
  lattice (`Sample` is a subclass of `Lattice`); they are input of the resolution,
  not of the crystallography.

## 6. Weak points of the present code

Things not to carry over. None of them is planned to be repaired here.

| Found | Evidence |
|---|---|
| An angle between two vectors without a sign was used for the direction of (h, k, l), so half of all reflections got a wrong A3 | run; fixed in `b0054e8`, A3 now uses UB |
| The docstring says b* ∥ y. The code has a ∥ x, b in the xy plane and c* ∥ z; b* isn't along y in a triclinic lattice | run, B of 4, 5, 7 Å, 85, 100, 115° |
| `lattice_type` raises an error for valid lattices: tetragonal with b = c, monoclinic with a = c, triclinic with two equal angles | run |
| Impossible angles (60, 60, 170°) give a UB full of `nan`, only with a numpy warning | run |
| A negative lattice parameter is accepted | run |
| Parallel or zero o₁, o₂ give `LinAlgError: Singular matrix`, which doesn't name the cause | run |
| UB stays the old one when the list of lattice parameters or the array o₁ is changed in place | run |
| The test for the scattering plane has a fixed tolerance of 1e-10 Å⁻¹. Points with (h, k, l) rounded to four decimals are refused: 13,439 of 20,000 in the plane of (1, 1, 0) and (−1, 2, 1) | run |
| Loading a Takin `.taz` file ignores its lattice: the sample is always cubic, 5 Å, o₁ = (1, 0, 0), o₂ = (0, 1, 0) | read |

The last two are for `qespace_instrument` to solve: what counts as "in the plane"
depends on the instrument.

## 7. How to check it

A crystallography that fits passes these, for an oblique lattice with o₁ and o₂ off
the axes and not perpendicular. A cubic lattice hides most errors.

1. |Q| = 2π/d, with 1/d² from the lattice parameters.
2. (UB)ᵀ UB is (2π)² times the inverse of the matrix of products a·a, a·b, ...
3. det UB > 0; UB o₁ = (+, 0, 0); UB o₂ = (any, +, 0).
4. (h, k, l) and (−h, −k, −l) are 180° apart in φ.

Numbers to compare with: a, b, c = 4, 5, 7 Å, α, β, γ = 85, 100, 115°,
o₁ = (1, 1, 0), o₂ = (−1, 2, 1). They were calculated from the formulas of
section 4; the present code agrees with UB within 1e-12 Å⁻¹.

    UB =  1.541867   1.107159   0.084070
         -0.780842   0.780842   0.191814
          0.295723  -0.295723   0.887169        (1/Å)

| (h, k, l) | \|Q\| (Å⁻¹) | φ (degrees) | in the plane |
|---|---|---|---|
| (1, 1, 0) | 2.649025 | 0 | yes |
| (−1, 2, 1) | 2.644845 | 73.3792 | yes |
| (1, −2, −1) | 2.644845 | −106.6208 | yes |
| (1, 0, 0) | 1.753431 | −26.8589 | no, z = 0.295723 |

Once `qespace_crystallography` replaces `Lattice` and the orientation part of
`Sample` here, the tests of `qespace_instrument` (267 at `34e1f7f`) tell whether
angles, resolution and convolutions stayed the same.

## 8. Open questions for the maintainer

- **Q1.** Does `qespace_crystallography` provide UB from o₁ and o₂ (N3), or only the
  lattice, with the orientation kept in `qespace_instrument`? Any diffraction
  experiment needs UB, which speaks for the first. The choice of o₁ along +x is then
  a convention both projects have to share.
- **Q2.** Can the objects be changed after they are made, or is a changed copy made
  instead (N6)?
- **Q3.** Who owns the d-spacings of monochromator crystals: crystallography, the
  planned `qespace_neutrondata`, or `qespace_instrument`?
