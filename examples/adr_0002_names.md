# ADR-0002: are the names unambiguous?

A list of the vector quantities this package has or may meet, to judge ADR-0002
on. Status: for the maintainer's decision. The runnable version is
`adr_0002_names.py`.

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
name under ADR-0002 leaves one reading.

| # | Quantity | Now | ADR-0002 | Clear |
|---|---|---|---|---|
| 1 | position of an atom | `Atom.r` | `r_uvw`, `r_xyz` | yes |
| 2 | index of a unit cell, integers | `n_uvw` | `n_uvw` | yes, if `n` is only this (G1) |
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
| 13 | Q of a mounted crystal | `hkl2xyz`, `LatticeOriented` | `Q_sample` | yes; **today it isn't** (G3) |
| 14 | Q on the instrument | — | `Q_lab` | yes |
| 15 | propagation vector | `modulation_vector` | `k_hkl` | yes, with its cell (G4) |
| 16 | magnetic moment | `Atom.m` | `m_xyz` | yes |
| 17 | moment in a magnetic CIF, along unit vectors | — | none | **no** (G5) |
| 18 | moment of a mounted crystal | — | `m_sample` | yes |
| 19 | vector given to an operation | `vector` | none | **no** (G5) |
| 20 | g-tensor, anisotropy tensor | `g_tensor`, `aniso_mat` | none | **no** (G6) |
| 21 | rotation part of an operation | `matrix` | W (lattice), R (Cartesian) | yes, by CONV-0006 |
| 22 | A, B, U, UB, G | same | no suffix | yes, by their CONVs |
| 23 | r or Q in two cells (parent, magnetic) | — | `Q_hkl` twice | **no** (G4) |
| 24 | text of an operation, "x, y, z, +1" | `xyz_str` | open, e.g. `triplet` | yes, once renamed |
| 25 | lengths, angles, \|Q\|, d-spacing | various | no suffix | yes, scalars |

## The gaps

**G1. `n` has two meanings.** The index of a cell (`n_uvw`) and the axis of a
rotation (`rotate(n, angle)`). Proposal: `n` is only the cell index; axes and
normals are `axis_...`.

**G2. Integers don't show.** `n_uvw` says integer by its letter, `Q_hkl` doesn't.
In this package a reflection and a scan point use the same formulas. Proposal: no
new name; a function that needs integers checks for them.

**G3. `xyz` means two frames today.** For the same (0, 1, 0), `hkl2xyz` gives the
crystal frame in `Lattice` and the sample frame in `LatticeOriented`, where the
class replaces the method. Proposal: `hkl2xyz` always gives the crystal frame;
the oriented lattice adds `hkl2sample` and `uvw2sample`.

**G4. Fractional components need a cell.** They don't depend on the frame, but
(½, 0, 0) of the parent cell is (1, 0, 0) in a cell doubled along a. No suffix
says which. Inside one crystal there is one cell, so this appears only where
cells are changed. Proposal: there, and only there, the cell is a word in front:
`parent_Q_hkl`, `magnetic_Q_hkl`.

**G5. A moment along the lattice axes has no name.** `m_uvw` would be wrong: it
would mean m = u a + v b + w c, with the lattice vectors themselves. Published
moments use unit vectors along a, b, c. Proposal: a sixth suffix, `_abc`:
components along unit vectors parallel to a, b, c, in the unit of the quantity.
Needed where a CIF file is read, nowhere else.

**G6. Tensors have a frame too.** ADR-0002 speaks of vectors, and exempts only
matrices with their own symbol. The g-tensor has components in a frame like a
moment. Proposal: the same suffixes for tensors, `g_xyz`.
