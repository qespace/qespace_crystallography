"""The names of ADR-0002 on one crystal, from atoms to the instrument.

A mock-up for the maintainer's decision, not an API. The names on the left are
those of ADR-0002 with the proposals G1 to G6 of `adr_0002_names.md`; the
calculation is plain numpy on the matrices A and B of the package.

Relies on the drafts CONV-0001 to CONV-0006. Run with
`uv run python examples/adr_0002_names.py`.
"""
import numpy as np

from qespace_crystallography.lattice import Lattice

np.set_printoptions(precision=3, suppress=True)


def show(name, value, unit, says):
    value = np.asarray(value) + 0                # + 0 prints -0. as 0.
    print(f"  {name:16} {str(value):26} {unit:6} {says}")


lattice = Lattice((4, 5, 7, 85, 100, 115))       # Å, degrees; invented, oblique
A, B = lattice.A, lattice.B

print("Direct space")
r1_uvw = np.array([0.1, 0.2, 0.3])
r2_uvw = np.array([0.6, 0.7, 0.9])
n_uvw = np.array([-1, 0, 0])                     # integers: the cell of atom 2
d_uvw = r2_uvw + n_uvw - r1_uvw
d_xyz = A @ d_uvw
show("r1_uvw", r1_uvw, "", "position in the cell")
show("n_uvw", n_uvw, "", "index of a unit cell, integers")
show("d_uvw", d_uvw, "", "from atom 1 to atom 2 in cell n")
show("d_xyz", d_xyz, "A", "the same vector, crystal frame")

print("Reciprocal space")
Q_hkl = np.array([0.5, 0, 1.25])                 # a scan point, not a reflection
Q_xyz = B @ Q_hkl
show("Q_hkl", Q_hkl, "", "any point, integers or not")
show("Q_xyz", Q_xyz, "1/A", "crystal frame")
print(f"  Q.d = {Q_xyz @ d_xyz:.4f} = 2 pi (hu + kv + lw) = {2 * np.pi * Q_hkl @ d_uvw:.4f}")

print("The crystal is mounted: o1 along +x, o2 in the xy plane (CONV-0005)")
o1_hkl, o2_hkl = np.array([1, 1, 0]), np.array([-1, 2, 1])
x = B @ o1_hkl / np.linalg.norm(B @ o1_hkl)
z = np.cross(B @ o1_hkl, B @ o2_hkl)
z /= np.linalg.norm(z)
U = np.array([x, np.cross(z, x), z])             # crystal frame to sample frame
show("o1_sample", U @ B @ o1_hkl, "1/A", "along +x")
show("o2_sample", U @ B @ o2_hkl, "1/A", "in the xy plane")
show("Q_sample", U @ Q_xyz, "1/A", "the same Q, other axes")
show("d_sample", U @ d_xyz, "A", "the same U for direct space")

print("The instrument turns the sample (by 30 degrees about z, invented)")
c, s = np.cos(np.radians(30)), np.sin(np.radians(30))
R_lab = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
show("Q_lab", R_lab @ U @ Q_xyz, "1/A", "belongs to the instrument package")

print("A magnetic moment, as published in a magnetic CIF file")
m_abc = np.array([3.0, 3.0, 0.0])                # along unit vectors (G5)
D = np.diag([4, 5, 7])
m_xyz = A @ np.linalg.inv(D) @ m_abc
show("m_abc", m_abc, "mu_B", "unit vectors along a, b, c")
show("m_xyz", m_xyz, "mu_B", f"crystal frame, |m| = {np.linalg.norm(m_xyz):.3f}")
print(f"  taken for m_xyz it would be   |m| = {np.linalg.norm(m_abc):.3f}")
print(f"  taken for m_uvw it would be   |m| = {np.linalg.norm(A @ m_abc):.3f}")

print("The same point in two cells (G4)")
P = np.diag([2, 1, 1])                           # magnetic cell: 2a, b, c
parent_Q_hkl = np.array([0.5, 0, 0])
magnetic_Q_hkl = P.T @ parent_Q_hkl
show("parent_Q_hkl", parent_Q_hkl, "", "cell a, b, c")
show("magnetic_Q_hkl", magnetic_Q_hkl, "", "cell 2a, b, c: the same Q")
print("  same Q_xyz before turning the frame:",
      np.allclose(B @ parent_Q_hkl, 2 * np.pi * np.linalg.inv(A @ P).T @ magnetic_Q_hkl))
