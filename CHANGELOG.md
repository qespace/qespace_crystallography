# Changelog

Changes that users of `qespace_crystallography` notice, newest first. Each
release lists the breaking changes first (`DEV.md`, "Versioning"). Issue IDs
such as A9 refer to `AUDIT.md`, decisions to `decisions/`.

## Unreleased

Nothing is released yet, so names and units change without deprecated aliases
(maintainer, 2026-12-14).

### Breaking

- **A lattice is fixed once it is made** (ADR-0003, A19). The setters `a`, `b`,
  `c`, `alpha`, `beta`, `gamma`, `updateOrientation` and `constructU` are gone.
  `replace` gives a changed copy, `lattice.replace(a=4.02)`; for a mounted
  crystal also `replace(orientation=...)`. A `Crystal` has none: make a new one.
  Matrices are handed out read-only, and `lattice_parameters` is a tuple.
- **UB from two reflections is right** (CONV-0005, A9). Before, the second
  reflection left the scattering plane unless the two were perpendicular. In the
  cell 4, 5, 7 Å; 85°, 100°, 115° with (1, 1, 0), (−1, 2, 1), UB changes by up to
  0.0098 Å⁻¹; in a cubic cell of 4 Å with (1, 1, 0), (0, 1, 2), Q of the second
  was 0.41 Å⁻¹ out of the plane.
- **`xyz` is always the crystal frame** (ADR-0002, A26). For a mounted crystal,
  `hkl2xyz`, `uvw2xyz`, `xyz2hkl` and `xyz2uvw` gave the sample frame; they now
  give the crystal frame, as for a lattice alone. The sample frame has
  `hkl2sample`, `uvw2sample`, `sample2hkl` and `sample2uvw`.
- **Angles are in degrees** (CONV-0002, A10): `get_tth`, `scattering_angle` and
  `get_angle_between_planes` returned radians, 57.3 times less.
- **`is_in_scattering_plane` compares |z| with |Q|** (A27). Before, every point
  below the plane counted as in it. The limit is |z| ≤ 10⁻⁵ |Q|
  (`tolerances.geometric`), before z < 10⁻⁷ Å⁻¹.
- **Bad input raises `ValueError`, naming the cause** (A18): lattice parameters
  that aren't finite or don't make a cell (before `AssertionError`, or a volume
  of `nan`), parallel or zero reflections, a matrix U that isn't a proper
  rotation, a wavelength too long to reach a reflection (before `nan`).
- **Removed:** the orientation from one reflection, which doesn't fix U;
  `lattice_type` (A32), which refused valid lattices; `abg_rad`.
- **Renamed:** `abc` and `abg` of a lattice are `lengths` and `angles`.
- **Removed with the split from spinwaves:** `SpinW`, `Coupling`,
  `Crystal.is_respectful_DMI`, `utils.symmetry.transform_coupling`.

### Added

- `abc2xyz` turns components along unit vectors parallel to a, b, c, the form of
  published magnetic moments, into Cartesian components of the crystal frame.
- Tests of the lattice and of CONV-0001 to CONV-0005, in triclinic cells, against
  values calculated independently.

### Fixed

- The package can be built and installed: the build pointed at the `spinwaves`
  module.
- The docstrings of `Lattice` and `LatticeOriented` state the frame the code uses
  (A8): c* along z and B lower triangular, not b* along y.
