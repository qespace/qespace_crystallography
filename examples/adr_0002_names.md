# ADR-0002: are the names unambiguous?

A list of the vector quantities this package has or may meet, on which ADR-0002
was judged. Status: decided by the maintainer on 2026-12-14, to be tested in the
implementation. The runnable version is `adr_0002_names.py`.

## The combinations

Frame (crystal, sample, lab) × axes (lattice, Cartesian) × space (direct,
reciprocal) would be 12. Components along the lattice axes don't depend on the
frame, so 8 remain:

| Axes | Frame | Direct space | Reciprocal space |
|---|---|---|---|
| lattice | none needed | `_uvw` | `_hkl` |
| Cartesian | crystal | `r_xyz` | `Q_xyz` |
| Cartesian | sample | `r_sample` | `Q_sample` |
| Cartesian | lab | `r_lab` | `Q_lab` |

In the Cartesian rows the suffix is the same for both spaces; the letter in front
tells them apart. The axes are the same, only the unit differs (Å or Å⁻¹).

## The quantities

"Now" is the name in the code; "—" means it isn't there. "Clear" says whether the
name leaves one reading.

| # | Quantity | Now | ADR-0002 | Clear |
|---|---|---|---|---|
| 1 | position of an atom | `Atom.r` | `r_uvw`, `r_xyz` | yes |
| 2 | index of a unit cell, integers | `n_uvw` | `n_uvw` | yes, `n` is only this (G1) |
| 3 | vector between two atoms | `d_uvw`, `d_xyz` | same | yes; `d` alone is also the d-spacing |
| 4 | translation of an operation, w | `translation` | `w_uvw` | yes |
| 5 | shift of the origin, p | — | `p_uvw` | yes |
| 6 | direction along a zone axis [uvw] | — | `axis_uvw` | yes |
| 7 | normal of a plane (hkl) | `v1`, `v2` | `axis_hkl` | yes |
| 8 | axis of a rotation | `n` | `axis_xyz` | yes; a direction has no space |
| 9 | point of reciprocal space | `hkl` | `Q_hkl`, `Q_xyz` | yes |
| 10 | reciprocal-lattice point, integers | `hkl` | `Q_hkl` | yes, but integers don't show (G2) |
| 11 | points of a path | `main_qs` | `Q_hkl` | yes |
| 12 | mounting reflections o₁, o₂ | `orientation` | `o1_hkl`, `o2_hkl` | yes |
| 13 | Q of a mounted crystal | `hkl2xyz`, `LatticeOriented` | `Q_sample` | yes; today it isn't (G3) |
| 14 | Q on the instrument | — | `Q_lab` | yes |
| 15 | propagation vector | `modulation_vector` | `k_hkl` | yes, inside one cell (G4) |
| 16 | magnetic moment | `Atom.m` | `m_xyz` | yes |
| 17 | moment in a magnetic CIF, along unit vectors | — | `m_abc`, for reading only | yes (G5) |
| 18 | moment of a mounted crystal | — | `m_sample` | yes |
| 19 | vector given to an operation | `vector` | `m_xyz`, with the lattice | yes |
| 20 | g-tensor, anisotropy tensor | `g_tensor`, `aniso_mat` | `g_xyz`, `aniso_xyz` | yes (G6) |
| 21 | rotation part of an operation | `matrix` | W (lattice), R (Cartesian) | yes, by CONV-0006 |
| 22 | A, B, U, UB, G | same | no suffix | yes, by their CONVs |
| 23 | r or Q in two cells (parent, magnetic) | — | `Q_hkl` twice | **no**, parked (G4) |
| 24 | text of an operation, "x, y, z, +1" | `xyz_str`, `from_xyz_strings` | `symop_str`, `from_strings` | yes |
| 25 | lengths, angles, \|Q\|, d-spacing | various | no suffix | yes, scalars |

## The gaps, as decided

**G1. `n` had two meanings**, the index of a cell and the axis of a rotation. `n`
is only the cell index; axes and normals are `axis_...`.

**G2. Integers don't show.** No new name; a function that needs integers checks for
them.

**G3. `xyz` means two frames in the code.** For the same (0, 1, 0), `hkl2xyz` gives
the crystal frame in `Lattice` and the sample frame in `LatticeOriented`
(`AUDIT.md` A26). `_xyz` is always the crystal frame; the mounted crystal adds
`hkl2sample` and `uvw2sample`.

**G4. Fractional components need a cell.** (½, 0, 0) of the parent cell is (1, 0, 0)
in a cell doubled along a. Parked until the package converts between cells
(`AUDIT.md` A30).

**G5. A published moment had no name.** It is given along unit vectors parallel to
a, b, c. `m_uvw` would be wrong: it would mean m = u a + v b + w c, with the
lattice vectors themselves. The suffix `_abc` is for reading only, with a
conversion by the lattice, and is never stored:

    lattice = Lattice((4, 5, 7, 85, 100, 115))
    Atom(r_uvw=(0.1, 0.2, 0.3), m_xyz=lattice.abc2xyz((1, 1, 0)))

**G6. Tensors have a frame too.** They take the same suffixes, `g_xyz`.
