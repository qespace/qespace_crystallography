# -*- coding: utf-8 -*-
r"""Tests lattice math

"""
import logging
import warnings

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
# Exact positions (ADR-0001; AUDIT.md A14 to A16, A2, R-SN): kept as given, moved exactly,
# a special position or atoms too close are warned about, never moved

F = Fraction

def build(cell, generators, atoms):
    '''A crystal, and the messages of the warnings it gave while it was made.'''
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        crystal = Crystal(cell, MSG=MSG.from_strings(generators), atoms=atoms)
    return crystal, [str(w.message) for w in caught]

def special(messages):
    return [m for m in messages if 'special position' in m]

def close(messages):
    return [m for m in messages if 'minimum distance' in m]

def hexagonal_distance(a, d_uvw):
    '''|d| in Å for a d_uvw in the ab plane of a hexagonal cell: G = a^2 [[1, -1/2], [-1/2, 1]].'''
    dx, dy = d_uvw
    return a * np.sqrt(dx**2 + dy**2 - dx * dy)

P1 = ['x, y, z, +1']
P1BAR = ['-x, -y, -z, +1']
P3 = ['-y, x-y, z, +1']
P4MMM = ['-y, x, z, +1', '-x, -y, -z, +1', 'x, -y, z, +1']                  # order 16, ITA No. 123
P63MMC = ['-y, x-y, z, +1', '-x, -y, z+1/2, +1', 'y, x, -z, +1', '-x, -y, -z, +1']   # order 24, ITA No. 194
# The operations of P6_3/mmc that keep b: {1, 2_1 along c, 2 along b, -1} and their products, order 8,
# derived by hand. Its counts are those of AUDIT.md R-SN: Sn at (1/3, 2/3, 1/4) 2, at (0.33333, 0.66667, 1/4)
# 4, at (0.333332, 0.666666, 1/4) 2. The magnetic group of R-SN isn't in this repository; time reversal
# doesn't change positions, so its operations are taken without it here.
MN3SN = ['-x, -y, z+1/2, +1', '-x, -x+y, -z, +1', '-x, -y, -z, +1']
HEX = (5.7, 5.7, 4.5, 90, 90, 120)       # Å, degrees; approx, near Mn3Sn, not a literature value
CUBIC = (4.0, 4.0, 4.0, 90, 90, 90)      # Å, degrees; invented
TETRAGONAL = (4.0, 4.0, 6.0, 90, 90, 90) # Å, degrees; invented

def test_groups_of_the_tests():
    assert [MSG.from_strings(g).order for g in (P1, P1BAR, P3, P4MMM, P63MMC, MN3SN)] == [1, 2, 3, 16, 24, 8]


def test_beside_inversion_centre():
    '''(0.0004, 0, 0) beside the centre of P-1: 2 atoms, at 0.0004 and 0.9996 as given.'''
    crystal, _ = build(CUBIC, P1BAR, [Atom(label='Fe', r=(0.0004, 0, 0))])
    assert sorted(atom.r_uvw for atom in crystal.atoms_all) == [(F(4, 10000), 0, 0), (F(9996, 10000), 0, 0)]


# group, cell, position as given, atoms; derived by hand: the orbit is the order of the group over the
# order of the site symmetry, International Tables, Vol. A, for P-1, P3, P4/mmm and P6_3/mmc
MULTIPLICITIES = [
    (P1BAR, CUBIC, (F(1, 10), F(1, 5), F(3, 10)), 2),
    (P1BAR, CUBIC, ('0.1', '0.2', '0.3'), 2),
    (P1BAR, CUBIC, (0.1, 0.2, 0.3), 2),
    (P1BAR, CUBIC, (F(1, 2), 0, F(1, 2)), 1),
    (P1BAR, CUBIC, ('1/2', '0', '0.5'), 1),
    (P1BAR, CUBIC, (0.5, 0, 0.5), 1),
    (P1BAR, CUBIC, (1.5, -1, 2), 1),                   # a whole cell off
    (P3, HEX, (F(1, 3), F(2, 3), F(1, 4)), 1),
    (P3, HEX, ('1/3', '2/3', '1/4'), 1),
    (P3, HEX, ('-2/3', '5/3', '0.25'), 1),             # (1/3, 2/3, 1/4) a whole cell off
    (P3, HEX, (0, 0, 0.3), 1),
    (P3, HEX, (0.1, 0.2, 0.3), 3),
    (P3, HEX, (1/3, 2/3, 0.25), 1),                    # the floats of 1/3, 2/3
    (P3, HEX, (1 - 2/3, 2/3, 0.25), 3),                # 0.33333333333333337: not the float of 1/3
    (P3, HEX, ('0.3333', '0.6667', '0.25'), 3),        # rounded decimals
    (P3, HEX, (0.3333, 0.6667, 0.25), 3),
    (P4MMM, TETRAGONAL, (0, 0, 0), 1),                 # 1a
    (P4MMM, TETRAGONAL, (0.5, 0.5, 0.5), 1),           # 1d
    (P4MMM, TETRAGONAL, ('0', '1/2', '0'), 2),         # 2f
    (P4MMM, TETRAGONAL, (0, 0.5, 0.3), 4),             # 4i
    (P4MMM, TETRAGONAL, (0.2, 0, 0), 4),               # 4l
    (P4MMM, TETRAGONAL, (0.2, 0.2, 0), 4),             # 4j
    (P4MMM, TETRAGONAL, (F(1, 5), F(1, 2), 0), 4),     # 4n
    (P4MMM, TETRAGONAL, (0.2, 0.2001, 0), 8),          # beside 4j, on the mirror z = 0: 8r
    (P4MMM, TETRAGONAL, (0.1, 0.2, 0.3), 16),          # 16u
    (P4MMM, TETRAGONAL, (0.5, 0.4999, 0.5), 4),        # beside 1d, on the mirrors x = 1/2, z = 1/2
    (P63MMC, HEX, (F(1, 3), F(2, 3), F(1, 4)), 2),     # 2c
    (P63MMC, HEX, (0.33333, 0.66667, 0.25), 6),        # 6h: x + y = 1 exactly, on the mirror -y, -x, z
    (MN3SN, HEX, (F(1, 3), F(2, 3), F(1, 4)), 2),
    (MN3SN, HEX, (0.33333, 0.66667, 0.25), 4),
    (MN3SN, HEX, (0.333332, 0.666666, 0.25), 2),
]

@pytest.mark.parametrize('generators, cell, r, atoms', MULTIPLICITIES)
def test_multiplicities(generators, cell, r, atoms):
    '''Number of atoms from fractions, text, floats and rounded decimals; orbit x site symmetry = order.'''
    crystal, _ = build(cell, generators, [Atom(label='X', r=r)])
    assert len(crystal.atoms_all) == atoms
    for atom in crystal.atoms_all:
        assert len(crystal.MSG.get_point_symmetry(atom.r_uvw)) * atoms == crystal.MSG.order


def test_atoms_of_a_crystal_are_exact():
    '''(1/3, 2/3, 1/4) in P6_3/mmc: the two atoms of 2c, exactly.'''
    crystal, _ = build(HEX, P63MMC, [Atom(label='Sn', r=(F(1, 3), F(2, 3), F(1, 4)))])
    assert sorted(atom.r_uvw for atom in crystal.atoms_all) == [(F(1, 3), F(2, 3), F(1, 4)), (F(2, 3), F(1, 3), F(3, 4))]


@pytest.mark.parametrize('oxygen', [False, True])
def test_published_coordinates_read_back(oxygen):
    '''GdMn2O5, Table 2 of Perez-Mato et al. (2015): each atom given reads back as printed; the counts
    of the symmetry step stand, 24 magnetic atoms, 64 with the 40 O.'''
    crystal = gdmn2o5(ARBITRARY_CELLS[0], oxygen=oxygen)
    given = [r_uvw for _, r_uvw, _, _ in GDMN2O5_ATOMS] + (GDMN2O5_OXYGEN if oxygen else [])
    assert [atom.r_uvw for atom in crystal.atoms_unique] == [tuple(F(repr(x)) for x in r) for r in given]
    assert len(crystal.atoms_magnetic) == 24
    assert len(crystal.atoms_all) == (64 if oxygen else 24)


#########################################################################################
# Mn3Sn, AUDIT.md R-SN: rounded coordinates near a special position

SN_EXACT = (F(1, 3), F(2, 3), F(1, 4))
SN_PRINTED = (0.33333, 0.66667, 0.25)

@pytest.mark.parametrize('generators', [MN3SN, P63MMC])
def test_r_sn_exact_no_warning(generators):
    crystal, messages = build(HEX, generators, [Atom(label='Sn', r=SN_EXACT)])
    assert len(crystal.atoms_all) == 2
    assert messages == []

@pytest.mark.parametrize('generators, atoms', [(MN3SN, 4), (P63MMC, 6)])
def test_r_sn_printed_count(generators, atoms):
    crystal, _ = build(HEX, generators, [Atom(label='Sn', r=SN_PRINTED)])
    assert len(crystal.atoms_all) == atoms

def test_r_sn_printed_warns_p63mmc():
    '''In P6_3/mmc the special position is the point 2c, (1/3, 2/3, 1/4): at |d| = a sqrt(dx^2 + dy^2 - dx dy),
    d = (0.33333 - 1/3, 0.66667 - 2/3), 3.3e-5 Å for a = 5.7 Å.'''
    _, messages = build(HEX, P63MMC, [Atom(label='Sn', r=SN_PRINTED)])
    distance = hexagonal_distance(HEX[0], (0.33333 - 1/3, 0.66667 - 2/3))
    assert len(special(messages)) == 1
    message = special(messages)[0]
    assert 'Sn' in message and '(1/3, 2/3, 1/4)' in message and f'{distance:.3g} Å' in message
    assert len(close(messages)) == 1

def test_r_sn_printed_warns_mn3sn():
    '''In the group MN3SN the special position near Sn is the line (2y, y, 1/4), x = 2y - 1, kept by
    x, x-y, z; (1/3, 2/3, 1/4) is a point of it with no more symmetry. With e = 2 * 0.66667 - 1 - 0.33333
    = 1e-5, the point (2y - 1, y) nearest to (0.33333, 0.66667) in the metric is y = 0.66667 - e/2, at a e/2
    = 2.85e-5 Å. The atom and its image under x, x-y, z, (0.33333, 0.66666, 1/4), are a e = 5.7e-5 Å apart.'''
    _, messages = build(HEX, MN3SN, [Atom(label='Sn', r=SN_PRINTED)])
    a, e = HEX[0], 1e-5
    assert len(special(messages)) == 1
    message = special(messages)[0]
    assert 'Sn' in message and '(2y, y, 1/4)' in message and f'{a * e / 2:.3g} Å' in message
    assert len(close(messages)) == 1
    assert f'{a * e:.3g} Å' in close(messages)[0]

def test_r_sn_on_the_line_no_warning():
    '''(0.333332, 0.666666, 1/4) lies on the line (2y, y, 1/4) of MN3SN exactly: 2 atoms, no warning.'''
    crystal, messages = build(HEX, MN3SN, [Atom(label='Sn', r=(0.333332, 0.666666, 0.25))])
    assert len(crystal.atoms_all) == 2
    assert messages == []
    assert crystal.atoms_unique[0].r_uvw == (F(333332, 10**6), F(666666, 10**6), F(1, 4))


#########################################################################################
# A site close to a special position on purpose stays where it is

def test_site_near_special_position_stays_and_warns():
    '''x = 0.000125 beside the centre of P-1 in a cell of 4 Å: 5e-4 Å from (0, 0, 0), within 1e-3 Å.'''
    crystal, messages = build(CUBIC, P1BAR, [Atom(label='Fe', r=(0.000125, 0, 0))])
    assert len(crystal.atoms_all) == 2
    assert crystal.atoms_unique[0].r_uvw == (F(125, 10**6), 0, 0)
    assert len(special(messages)) == 1
    assert 'Fe' in special(messages)[0] and '(0, 0, 0)' in special(messages)[0] and '0.0005 Å' in special(messages)[0]

def test_special_position_distance_from_config():
    atom = lambda: [Atom(label='Fe', r=(0.000125, 0, 0))]
    assert config.Tolerances().special_position == 1e-3
    with config.override_tolerances(special_position=4e-4):
        _, messages = build(CUBIC, P1BAR, atom())
    assert special(messages) == []
    _, messages = build(CUBIC, P1BAR, atom())
    assert len(special(messages)) == 1

def test_site_beyond_the_distance_no_special_warning():
    '''x = 0.0004 in a cell of 4 Å: 1.6e-3 Å from the centre, beyond 1e-3 Å; the pair is 3.2e-3 Å apart.'''
    crystal, messages = build(CUBIC, P1BAR, [Atom(label='Fe', r=(0.0004, 0, 0))])
    assert len(crystal.atoms_all) == 2
    assert special(messages) == []
    assert len(close(messages)) == 1 and '0.0032 Å' in close(messages)[0]

def test_near_a_line_names_the_line():
    '''(0.2, 0.2001, 0) in P4/mmm: 4e-4 * sin(45 deg) = 2.8e-4 Å from the line (x, x, 0), at (0.20005, 0.20005, 0).'''
    _, messages = build(TETRAGONAL, P4MMM, [Atom(label='Fe', r=(0.2, 0.2001, 0))])
    assert len(special(messages)) == 1
    message = special(messages)[0]
    assert '(x, x, 0)' in message and f'{4.0 * 1e-4 / np.sqrt(2):.3g} Å' in message


#########################################################################################
# Atoms closer than a minimum distance, with periodic images

TRICLINIC = (4.0, 5.0, 6.0, 80, 95, 110)    # Å, degrees; invented

def triclinic_distance(d_uvw):
    '''|d| in Å from the metric G_ij = a_i a_j cos(angle_ij) of TRICLINIC, by hand.'''
    a, b, c, alpha, beta, gamma = TRICLINIC
    cos = lambda x: np.cos(np.radians(x))
    G = np.array([[a*a, a*b*cos(gamma), a*c*cos(beta)],
                  [a*b*cos(gamma), b*b, b*c*cos(alpha)],
                  [a*c*cos(beta), b*c*cos(alpha), c*c]])
    d = np.array(d_uvw, dtype=float)
    return np.sqrt(d @ G @ d)

def test_close_atoms_across_the_cell_warn_once():
    '''(0.99, 0.495, 0.5) and (0.01, 0.505, 0.5) in P1: (0.02, 0.01, 0) apart across the cell, 0.0785 Å.'''
    atoms = [Atom(label='A', r=(0.99, 0.495, 0.5)), Atom(label='B', r=(0.01, 0.505, 0.5))]
    _, messages = build(TRICLINIC, P1, atoms)
    distance = triclinic_distance((0.02, 0.01, 0))
    assert len(close(messages)) == 1
    message = close(messages)[0]
    assert 'A' in message and 'B' in message and f'{distance:.3g} Å' in message
    assert special(messages) == []

def test_minimum_distance_from_config():
    atoms = lambda: [Atom(label='A', r=(0.99, 0.495, 0.5)), Atom(label='B', r=(0.01, 0.505, 0.5))]
    assert config.Tolerances().min_distance == 0.5
    with config.override_tolerances(min_distance=0.07):
        _, messages = build(TRICLINIC, P1, atoms())
    assert close(messages) == []
    with config.override_tolerances(min_distance=0.08):
        _, messages = build(TRICLINIC, P1, atoms())
    assert len(close(messages)) == 1

@pytest.mark.parametrize('r, atoms, warns', [
    ((1/3, 2/3, 0), 1, False),                 # the floats of 1/3, 2/3: on the 3-fold axis
    ((1 - 2/3, 2/3, 0), 3, True),              # 0.33333333333333337, 6e-17 off
    ((0.33333, 0.66667, 0), 3, True),          # printed
])
def test_floats_of_small_fractions(r, atoms, warns):
    '''A float that is the float of p/q, q <= 48, is p/q; other floats are their shortest decimal.'''
    crystal, messages = build(HEX, P3, [Atom(label='Sn', r=r)])
    assert len(crystal.atoms_all) == atoms
    assert (len(special(messages)), len(close(messages))) == ((1, 1) if warns else (0, 0))


SHEARED = (3.0, 3.0, 20.0, 90, 90, 8)      # Å, degrees; invented: gamma = 8 degrees

def test_close_atoms_through_a_far_image():
    '''(0, 0, 0) and (0.5, 0.45, 0) in P1 at gamma = 8 degrees: the nearest pair runs through an image
    beyond the nearest cell, 0.249 Å; brute force over the images -6..6 with the metric by hand.'''
    a, b, _, _, _, gamma = SHEARED
    cos = np.cos(np.radians(gamma))
    distance = min(np.sqrt((a * u)**2 + (b * v)**2 + 2 * a * b * cos * u * v)
                   for u in np.arange(-6, 7) + 0.5 for v in np.arange(-6, 7) + 0.45)
    assert round(distance, 3) == 0.249
    _, messages = build(SHEARED, P1, [Atom(label='A', r=(0, 0, 0)), Atom(label='B', r=(0.5, 0.45, 0))])
    assert len(close(messages)) == 1
    assert f'{distance:.3g} Å' in close(messages)[0]

def test_atoms_far_apart_no_warning():
    _, messages = build(TRICLINIC, P1BAR, [Atom(label='A', r=(0.1, 0.2, 0.3)), Atom(label='B', r=(0.6, 0.2, 0.3))])
    assert messages == []


#########################################################################################
# Every precision from config, read at call time (AUDIT.md A45)

def test_atom_lookup_within_the_geometric_tolerance():
    crystal = Crystal(TETRAGONAL, MSG=MSG.from_strings(P1), atoms=[Atom(label='Fe', r=(0, 0.5, 0.25), m=(0, 0, 1), s=1)])
    assert crystal.get_magatom_id((1 - 1e-9, 0.5, 0.25)) == 0           # a whole cell off
    with pytest.raises(LookupError):
        crystal.get_magatom_id((1e-4, 0.5, 0.25))
    with config.override_tolerances(geometric=1e-3):
        assert crystal.get_magatom_id((1e-4, 0.5, 0.25)) == 0
    assert crystal.get_magatom_id((F(1), F(1, 2), F(1, 4))) == 0

def test_moment_check_within_the_geometric_tolerance(caplog):
    '''On the mirror z = 0 only (0, 0, m) is allowed; (1e-4, 0, 1) is off by 1e-4 relative to |m|.'''
    def warned():
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger='Symmetry'):
            Crystal(TETRAGONAL, MSG=MSG.from_strings(['x, y, -z, +1']), atoms=[Atom(label='Fe', r=(0.1, 0.2, 0), m=(1e-4, 0, 1), s=1)])
        return any('does not respect symmetry' in record.getMessage() for record in caplog.records)
    assert warned()
    with config.override_tolerances(geometric=1e-3):
        assert not warned()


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