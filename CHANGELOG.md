# Changelog

Changes that users of `qespace_crystallography` notice, newest first. Each
release lists the breaking changes first (`DEV.md`, "Versioning"). Issue IDs
such as A9 refer to `AUDIT.md`, decisions to `decisions/`.

## Unreleased

Nothing is released yet, so names and units change without deprecated aliases
(maintainer, 2026-12-14).

### Breaking

- **Positions are kept as given** (ADR-0001, A14, A16). They were rounded to
  the nearest fraction with a denominator up to 1000, without a message:
  0.06975 became 68/975 and 0.0004 became 0, so an atom beside an inversion
  centre became one atom on it. Now text, integers and fractions are kept
  exactly; a float is read as p/q if it is bit for bit the float of p/q with
  q ≤ `config.tolerances.max_denominator` (48), so `1/3` stays 1/3, and by its
  shortest decimal otherwise, so 0.33333 is 33333/100000. Positions move back
  to the values given by up to 1.2·10⁻⁵ of the cell; atom counts change where
  a position was rounded onto a special one (0.0004 beside an inversion centre:
  2 atoms instead of 1). A coordinate that is no finite number is refused.
  `atom.config` and its `MAX_DENOMINATOR` are gone.
- **Positions move exactly** (A15): `mSymOp.transform_position` returns three
  `Fraction`s for a position of integers or fractions, instead of floats, and a
  crystal moves its atoms exactly. Generated atoms move by up to 4.2·10⁻⁵ of the
  cell against the old rounding.
- **Precisions are set in `config` only** (A45). `symmetry.group.MAX_GROUP_ORDER`
  is now `config.tolerances.max_group_order`. The check of moments in
  `Group.symmetrize` (A24) compares each component relative to the largest,
  within `tolerances.geometric`, instead of with numpy's default tolerances:
  moments below about 10⁻³ μ_B are now judged relative to their size.
- **Operations are read as written** (A23). `1/2+x` was read as `x`, and
  `x+1/2+1/2` as `x+1/2`, without a message. Terms now come in any order and are
  summed; anything else is refused with a `ValueError` that names the string.
  Translations are fractions: `x+0.5` is refused.
- **Renamed:** `MSG.from_xyz_strings` and `SG.from_xyz_strings` are
  `from_strings` (ADR-0002); `mSymOp.multiplicity` is `order`, with right values
  now (A40): 2 for a 2-fold axis and a mirror, 4 for a 4-fold axis, 6 for −3.
- **Removed:** `mSymOp.str` (use `to_string()`) and `mSymOp.symbol_HM`, which
  marked every operation as time-reversing (A12).
- **The symmetry of a site is right on cell boundaries** (A39).
  `get_point_symmetry` and `get_orbit` compare positions modulo a whole cell:
  (½, 0, 0) in P-1 had only the identity, (1/3, 2/3, z) on a 3-fold axis too.
  Positions may be given as fractions.
- **A symmetry that doesn't fit the lattice is refused** (A22): `Crystal` raises
  a `ValueError` unless every operation keeps the metric within
  `tolerances.geometric`, entry by entry. A 4-fold axis in a cell of 4 × 5 × 6 Å
  was accepted, and moments changed length.
- **Refused operations** (A21, A42): a translation by a whole cell with time
  reversal, such as `x+1, y, z, -1`, which would have become time reversal
  itself; a W with determinant other than ±1; a translation given as a float.
  Operations are fixed once made: `matrix` and `translation` are read-only.
- **The order of the operations of a group** follows the order of the
  generators, the same in every run (A41); it followed a random hash before.
- `cSymOp` reduces a translation to one cell, like `mSymOp`: `x+3/2` equals
  `x+1/2` (A43).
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

- `Atom.r_uvw`: the exact position, as three `Fraction`s in [0, 1) (A2).
- A `Crystal` warns, without moving anything, about atoms within
  `config.tolerances.special_position` (10⁻³ Å) of a special position, naming
  the site and the distance, and about atoms closer than
  `config.tolerances.min_distance` (0.5 Å), periodic images included.
- `config.tolerances` holds every precision and limit: also
  `special_position`, `min_distance`, `max_denominator`, `moment` (10⁻¹⁰ μ_B,
  below which a moment is zero) and `max_group_order` (1024).
- Any denominator in a translation, such as 1/8, 1/9 and 1/12, and integer
  entries of W beyond ±1, such as a mirror in the cell (a, a+b, c) (A25, A34).
  Groups must be finite: generators that make an infinite group, or more than
  `config.tolerances.max_group_order` operations, are refused before any table
  is made.
- Tests of CONV-0006, and of the magnetic groups of GdMn₂O₅ and NiO from
  Perez-Mato et al., Annu. Rev. Mater. Res. 45, 217 (2015), with the atoms of
  GdMn₂O₅.
- `abc2xyz` turns components along unit vectors parallel to a, b, c, the form of
  published magnetic moments, into Cartesian components of the crystal frame.
- Tests of the lattice and of CONV-0001 to CONV-0005, in triclinic cells, against
  values calculated independently.

### Fixed

- `Crystal.get_magatom_id` finds an atom across the cell boundary, such as at
  1 − 10⁻⁹ for 0, and compares exact positions exactly; it used numpy's default
  tolerances.
- Products and inverses of operations are exact; building a group is about three
  times faster (NiO: 0.6 s instead of 2.1 s).
- The `MSG` docstring no longer says that anti-translations don't work (A13).
- The package can be built and installed: the build pointed at the `spinwaves`
  module.
- The docstrings of `Lattice` and `LatticeOriented` state the frame the code uses
  (A8): c* along z and B lower triangular, not b* along y.
