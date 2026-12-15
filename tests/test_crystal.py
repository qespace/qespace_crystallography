# -*- coding: utf-8 -*-
r"""Tests lattice math

"""
import logging

import numpy as np
from fractions import Fraction
import pytest

from qespace_crystallography import Crystal, MSG, Atom
from qespace_crystallography import config, mSymOp
from qespace_crystallography.lattice import Lattice

from .helpers import assert_no_numpy_scalar_repr
from .symmetry._references import GDMN2O5_ROWS, NIO_CENTRINGS, NIO_ROWS, nio_reference



def test_crystal_constructor():
    """Test construction of the lattice"""

    atoms = [ Atom(r=[0,0,1/4]), Atom(r=[1/3, 2/3, 3/4])]
    P_194 = MSG.from_strings(generators=[
        '-y,x-y,z, +1',
        '-x,-y,z+1/2, +1',
        'y,x,-z, +1',
        '-x,-y,-z, +1',
    ])

    print(P_194)
    a, c = 3.6, 12
    graphite = Crystal(lattice_parameters=[a,a,c, 90,90,120],
                      atoms=atoms,
                      MSG=P_194)

    print(graphite)


def test_get_atom_index():
    atoms = [ 
        Atom(label='A1', r=[0,0,1/4], m=[0,0,1], s=1/2),
        Atom(label='A2', r=[1/3, 2/3, 3/4], m=[0,0,1], s=1/2)
        ]
    P_194 = MSG.from_strings(generators=[
        '-y,x-y,z, +1',
        '-x,-y,z+1/2, -1',
        'y,x,-z, +1',
        '-x,-y,-z, -1',
    ])

    mag_graphite = Crystal(lattice_parameters=[3.6,3.6,12, 90,90,120],
                      atoms=atoms,
                      MSG=P_194)   

    assert mag_graphite.get_magatom_id([0, 0, 0.25]) == 0
    assert mag_graphite.get_magatom_id([0, 0, 0.75]) == 1
    assert mag_graphite.get_magatom_id([1/3, 2/3, 0.75]) == 2
    assert mag_graphite.get_magatom_id([2/3, 1/3, 0.25]) == 3

    with pytest.raises(LookupError) as e_info:
        mag_graphite.get_magatom_id([1/3, 1/3, 0.25]) == 3


def test_constructor_validators():
    # 1. Magnetic moment should obey MSG
    pass

#########################################################################################
# CONV-0006: moments where the group meets the lattice

def known(audit_id, why, **kwargs):
    return pytest.mark.xfail(strict=True, reason=f'AUDIT.md {audit_id}: {why}', **kwargs)

def atom_at(crystal, r_uvw):
    '''The one atom of `crystal` at `r_uvw`, modulo a whole cell.'''
    found = [atom for atom in crystal.atoms_all
             if np.allclose((atom.r - r_uvw + 0.5) % 1 - 0.5, 0, atol=1e-9)]
    assert len(found) == 1, (r_uvw, found)
    return found[0]

HEXAGONAL = (3.0, 3.0, 5.0, 90, 90, 120)                          # Å, degrees; invented
P6_PRIMED = ['-y, x-y, z, +1', '-x, -y, z, -1', 'x, y, -z, -1']   # 6'/m', order 12

def test_conv_0006_moments_hexagonal():
    '''m' = theta det(R) R m, R = A W A^-1, at each image W r + w; |m| the same on every site.'''
    group = MSG.from_strings(P6_PRIMED)
    r_uvw, m_xyz = np.array([0.1, 0.25, 0.3]), np.array([1.0, 0.5, 0.7])
    crystal = Crystal(HEXAGONAL, MSG=group, atoms=[Atom(label='Fe', r=r_uvw, m=m_xyz, s=1)])
    A = crystal.A

    assert len(crystal.atoms_all) == 12
    for g in group:
        R = A @ g.matrix @ np.linalg.inv(A)
        atom = atom_at(crystal, g.matrix @ r_uvw + g.translation)
        assert np.allclose(atom.m, g.time_reversal * np.linalg.det(R) * R @ m_xyz)
        assert np.isclose(np.linalg.norm(atom.m), np.linalg.norm(m_xyz))


def test_nio_atoms_and_moments():
    '''AUDIT.md R-MSG: 32 Ni, all +-(1, 1, -2) with the sign of cos(2 pi k.r); reference derived by brute force.'''
    sites, _ = nio_reference()
    group = MSG.from_strings([NIO_ROWS[1], NIO_ROWS[2], NIO_ROWS[4]] + NIO_CENTRINGS)   # Perez-Mato et al. (2015)
    cubic = (8.0, 8.0, 8.0, 90, 90, 90)          # Å, degrees; any cubic cell, the length doesn't enter
    crystal = Crystal(cubic, MSG=group, atoms=[Atom(label='Ni', r=(0, 0, 0), m=(1, 1, -2), s=1)])

    assert len(crystal.atoms_magnetic) == len(sites) == 32
    for r_uvw, m_xyz in sites.items():
        assert np.array_equal(atom_at(crystal, np.array(r_uvw, dtype=float)).m, m_xyz)


# GdMn2O5, Table 2 of Perez-Mato et al. (2015): label, position as printed (fractional, cell 2a, b, c),
# moment along a, b, c (mu_B), |M| as printed. The O sites are used for counts only.
GDMN2O5_ATOMS = [
    ('Gd1_1', (0.06975, 0.17160, 0.0), (4.87, 1.63, 0.0), 5.14),
    ('Gd1_2', (0.93025, 0.82840, 0.0), (-4.51, -1.5, 0.0), 4.75),
    ('Mn1', (0.0, 0.5, 0.25510), (-2.85, 0.95, 0.0), 3.00),
    ('Mn2_1', (0.20590, 0.35180, 0.5), (3.8, -1.27, 0.0), 4.01),
    ('Mn2_2', (0.79410, 0.64820, 0.5), (3.8, -1.27, 0.0), 4.01),
]
GDMN2O5_OXYGEN = [(0.0, 0.0, 0.26970), (0.07630, 0.44860, 0.0), (0.92370, 0.55140, 0.0), (0.07270, 0.43560, 0.5),
                  (0.92730, 0.56440, 0.5), (0.19970, 0.20760, 0.24500), (0.80030, 0.79240, 0.24500)]
# The paper gives no lattice parameters: two arbitrary orthorhombic cells, not literature values (Å, degrees).
# Nothing tested depends on them, and with an orthorhombic cell, components along a, b, c are x, y, z.
ARBITRARY_CELLS = [(14.0, 8.0, 6.0, 90, 90, 90), (10.0, 12.0, 4.0, 90, 90, 90)]

def gdmn2o5(cell, moments=None, oxygen=False):
    '''GdMn2O5 in `cell`, with the group of rows 2, 3, 5 of Table 1 (helpers in symmetry/_references.py).

    Positions are the printed decimals; the package rounds them (AUDIT.md A14), which changes none of the
    counts or magnitudes tested: no printed coordinate is near a special value but the exact 0 and 1/2.
    Spin numbers only make the atoms magnetic.
    '''
    rows = [row for row, _ in GDMN2O5_ROWS]
    group = MSG.from_strings([rows[1], rows[2], rows[4]])
    lattice = Lattice(cell)
    moments = moments or {}
    atoms = [Atom(label=label, r=r_uvw, m=lattice.abc2xyz(moments.get(label, m_abc)), s=7/2 if label[:2] == 'Gd' else 2)
             for label, r_uvw, m_abc, _ in GDMN2O5_ATOMS]
    if oxygen:
        atoms += [Atom(label=f'O{n}', r=r_uvw) for n, r_uvw in enumerate(GDMN2O5_OXYGEN)]
    return Crystal(cell, MSG=group, atoms=atoms)

def site_of(atom):
    return atom.label.rsplit('_', 1)[0]

@pytest.mark.parametrize('cell', ARBITRARY_CELLS)
def test_gdmn2o5_atoms(cell, caplog):
    '''AUDIT.md R-MSG, A13: 24 magnetic atoms on sites of 4, 4, 8, 4, 4, each with the |M| of Table 2
    (within its rounding of 0.01 mu_B), Gd and Mn2 in the ab plane; no A24 warning for the published moments.'''
    with caplog.at_level(logging.WARNING, logger='Symmetry'):
        crystal = gdmn2o5(cell)
    assert not caplog.records

    assert len(crystal.atoms_magnetic) == 24
    counts = {label: sum(site_of(atom) == label for atom in crystal.atoms_magnetic) for label, *_ in GDMN2O5_ATOMS}
    assert counts == {'Gd1_1': 4, 'Gd1_2': 4, 'Mn1': 8, 'Mn2_1': 4, 'Mn2_2': 4}
    for label, _, _, M in GDMN2O5_ATOMS:
        for atom in crystal.atoms_magnetic:
            if site_of(atom) == label:
                assert abs(np.linalg.norm(atom.m) - M) <= 0.01, (label, atom.m)
                if label != 'Mn1':
                    assert atom.m[2] == 0

def test_gdmn2o5_oxygen_count():
    '''40 O in the cell (2a, b, c): 20 of Pbam doubled; sites of 8, 4, 4, 4, 4, 8, 8.'''
    crystal = gdmn2o5(ARBITRARY_CELLS[0], oxygen=True)
    oxygen = [atom for atom in crystal.atoms_all if atom.label.startswith('O')]
    assert len(oxygen) == 40
    assert sorted(sum(site_of(atom) == f'O{n}' for atom in oxygen) for n in range(7)) == [4, 4, 4, 4, 8, 8, 8]

@pytest.mark.parametrize('cell', ARBITRARY_CELLS)
def test_gdmn2o5_z_component_on_gd_warns(cell, caplog):
    '''A24, still a warning: m\'_001 (x, y, -z, -1) leaves Gd1_1 in place and forbids a z component.'''
    with caplog.at_level(logging.WARNING, logger='Symmetry'):
        gdmn2o5(cell, moments={'Gd1_1': (4.87, 1.63, 1.0)})
    assert any('does not respect symmetry' in record.getMessage() and 'Gd1_1' in record.getMessage()
               for record in caplog.records)


DOUBLED = ['x+1/2, y, z, -1', '-x, -y, -z, +1']     # a cell doubled along a, written out in test_magnetic_symmetry

def test_anti_translation_moments():
    '''The anti-translation reverses the moment, inversion keeps it.'''
    crystal = Crystal((8, 4, 4, 90, 90, 90), MSG=MSG.from_strings(DOUBLED),
                      atoms=[Atom(label='Fe', r=(0, 0, 0), m=(1, 2, 3), s=1)])
    assert len(crystal.atoms_all) == 2
    assert np.array_equal(atom_at(crystal, (0, 0, 0)).m, (1, 2, 3))
    assert np.array_equal(atom_at(crystal, (0.5, 0, 0)).m, (-1, -2, -3))


@pytest.mark.parametrize('generators, r_uvw, m_xyz', [
    (['x, y, -z, +1'], (0.1, 0.2, 0), (1, 0, 1)),              # a mirror normal to z allows only (0, 0, m)
    (DOUBLED, (0.25, 0, 0), (1, 0, 0)),                        # -x+1/2, -y, -z, -1 forbids every moment
])
def test_forbidden_moment_warns(caplog, generators, r_uvw, m_xyz):
    '''A24 stays a warning for now (maintainer, 2026-12-15).'''
    with caplog.at_level(logging.WARNING, logger='Symmetry'):
        Crystal((8, 4, 4, 90, 90, 90), MSG=MSG.from_strings(generators),
                atoms=[Atom(label='Fe', r=r_uvw, m=m_xyz, s=1)])
    assert any('does not respect symmetry' in record.getMessage() for record in caplog.records)


#########################################################################################
# A symmetry must fit the lattice (A22): W^T G W = G within `tolerances.geometric`

def cell_a_apb_c(a, b, c):
    '''Lengths and angles of the cell (a, a+b, c) of an orthorhombic lattice a, b, c.'''
    return (a, np.hypot(a, b), c, 90, 90, np.degrees(np.arccos(a / np.hypot(a, b))))

FITS = [
    ((3, 3, 5, 90, 90, 120), ['x-y, x, z, +1', '-x, -y, -z, +1']),             # hexagonal, 6/m
    ((5, 5, 5, 70, 70, 70), ['z, x, y, +1', '-x, -y, -z, +1']),                # rhombohedral, -3
    ((4, 5, 6, 90, 100, 90), ['-x, y, -z, +1', '-x, -y, -z, +1']),             # monoclinic, 2/m along b
    (cell_a_apb_c(4, 5, 6), ['-x-2y, y, z, +1']),                                # the mirror normal to a
]

@pytest.mark.parametrize('cell, generators', FITS)
def test_symmetry_that_fits_is_accepted(cell, generators):
    group = MSG.from_strings(generators)
    m_xyz = np.array([0.3, -0.4, 1.2])
    crystal = Crystal(cell, MSG=group, atoms=[Atom(label='Fe', r=(0.1, 0.2, 0.3), m=m_xyz, s=1)])
    assert len(crystal.atoms_all) == group.order
    for atom in crystal.atoms_all:
        assert np.isclose(np.linalg.norm(atom.m), np.linalg.norm(m_xyz))

@pytest.mark.parametrize('c', [6, 40])
def test_advisor_case_long_axis(c):
    '''a = 4, b = 4.001 A: 2.5e-4 relative, refused for c = 6 and for c = 40 A alike.'''
    with pytest.raises(ValueError, match='lattice'):
        Crystal((4, 4.001, c, 90, 90, 90), MSG=MSG.from_strings(['-y, x, z, +1']), atoms=[Atom(label='Fe', r=(0.1, 0.2, 0.3))])

@pytest.mark.parametrize('gamma', [90.0, 90.001])
def test_angle_mismatch_refused(gamma):
    '''The 4-fold axis needs gamma = 90 degrees; cos(90.001 deg) = 1.7e-5 is above the tolerance of 1e-5.'''
    build = lambda: Crystal((4, 4, 40, 90, 90, gamma), MSG=MSG.from_strings(['-y, x, z, +1']), atoms=[])
    if gamma == 90.0:
        build()
    else:
        with pytest.raises(ValueError, match='lattice'):
            build()

def test_four_fold_axis_in_orthorhombic_cell_refused():
    with pytest.raises(ValueError, match='lattice'):
        Crystal((4, 5, 6, 90, 90, 90), MSG=MSG.from_strings(['-y, x, z, +1']),
                atoms=[Atom(label='Fe', r=(0.1, 0.2, 0.3), m=(1, 0, 0), s=1)])

@pytest.mark.parametrize('c', [6, 40])
@pytest.mark.parametrize('factor', [0.1, 10])
def test_four_fold_axis_on_each_side_of_the_tolerance(factor, c):
    '''b = a (1 + delta): a relative difference well below the tolerance is accepted, well above it refused,
    the same for a short and a long c: a long axis must not hide a mismatch of the short ones.'''
    a = 4.0
    cell = (a, a * (1 + factor * config.tolerances.geometric), c, 90, 90, 90)
    build = lambda: Crystal(cell, MSG=MSG.from_strings(['-y, x, z, +1']), atoms=[Atom(label='Fe', r=(0.1, 0.2, 0.3))])
    if factor < 1:
        build()
    else:
        with pytest.raises(ValueError, match='lattice'):
            build()


#########################################################################################
# numpy 1/2 compatibility: scalar reprs changed to `np.float64(1.0)`

def test_crystal_repr():
    P4mm = MSG.from_strings(generators=['-y, x, z, +1', 'y, x, z, +1'])
    atoms = [Atom(label='Dy', r=(0.5, 0.5, 0), m=(0,0,5), s=2.5), Atom(label='Fe', r=(0.1, 0.1, 0), m=(1,1,0), s=2.5)]
    crystal = Crystal(lattice_parameters=(4,4,10, 90,90,90), MSG=P4mm, atoms=atoms)

    assert_no_numpy_scalar_repr(repr(crystal))
    assert_no_numpy_scalar_repr(str(crystal))


if __name__ == "__main__":
    # pytest.main()
    test_get_atom_index()


    ### Quick tests
    # import time
    # t_start = time.time()
    # P = MSG.from_strings(generators=[
    #     # '-y, x, z, +1', # 4_001
    #     # 'z, x, y, +1',    # 3_111
    #     # 'x+1/2, y+1/2, z+1/2, +1', # I centering
    #     '-x, -y, z, +1',    # 2_110
    #     # '-x, -y, -z, +1',   # -1
    #     # 'x, y, z, -1',   # 1'
    #     'y, x, z, +1'   # m_110
    #     ])
    # t_end = time.time()
    # for g in P:
    #     print(g.print())

    # print(P.order)
    # print(P.make_cayley_table())
    # print('Constructor and Cayley table', t_end-t_start)
    # print()
    # t_start = time.time()
    # P_subs = P.get_subgroups()
    # for P_sub in P_subs:
    #     print(P_sub)
    # t_end = time.time()
    # print('subgroups', t_end-t_start)
    # print('orders', [G.order for G in P_subs])

    # pos = [0, 0.5, 0.3]
    # print('point symmetry')
    # print(P.get_point_symmetry(pos))
    # print('orbit')
    # print(P.get_orbit(pos))