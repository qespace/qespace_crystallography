# -*- coding: utf-8 -*-
r"""Tests lattice math

"""
import os
import re
import subprocess
import sys
import time
import numpy as np
from fractions import Fraction
import pytest

from qespace_crystallography import config
from qespace_crystallography.symmetry.magnetic_symmetry import mSymOp, MSG

from qespace_crystallography.lattice import Lattice

from ..helpers import assert_no_numpy_scalar_repr
from ._references import (GDMN2O5_ROWS, NIO_CENTRINGS, NIO_ROW_7_PRINTED, NIO_ROWS, closure, nio_reference,
                          oh_matrices, operation_key, parse_rows)

g_1 = mSymOp.from_string('x, y, z, +1') # 1
g_m1 = mSymOp.from_string('-x, -y, -z, +1')  # -1
g_1p = mSymOp.from_string('x, y, z, -1') # 1'
g_3_111 = mSymOp.from_string('z, x, y, +1') # 3_111
g_3_001 = mSymOp.from_string('-y, x-y, z, +1')   # 3_001
g_2_110 = mSymOp.from_string('-x, -y, z, +1')   # 2_110
g_m_100 = mSymOp.from_string('-x, y, z, +1')   # 2_110

def test_mSymOp_constructor():
    """Test construction of the lattice"""

    # Identity
    assert np.all(g_1.matrix == np.array([[1,0,0] ,[0,1,0], [0,0,1]], dtype=int))
    assert np.all(g_1.translation == np.array([0,0,0], dtype=Fraction))
    assert g_1.time_reversal == 1
    assert g_1.to_string() == 'x, y, z, +1'
    
def test_mSymOp_multiplication():
    '''Test multiplication of symmetry elements'''

    assert g_m1*g_m1 == g_1
    assert g_3_001*g_3_001*g_3_001 == g_1
    assert g_m_100*g_m_100 == g_1

def test_MSG_construction():
    P4pom = MSG.from_strings(generators=[
        '-y,x,z,-1',
        '-x,-y,-z,+1'
    ])

    P4pom_bilbao = [
        'x,y,z,+1',
        '-x,-y,z,+1',
        '-x,-y,-z,+1',
        'x,y,-z,+1',
        '-y,x,z,-1',
        'y,-x,z,-1',
        'y,-x,-z,-1',
        '-y,x,-z,-1'
    ]
    assert set(mSymOp.from_string(s) for s in P4pom_bilbao) == set(g for g in P4pom)

    # This is non-standard setting
    I_P4_1p2p2 = MSG.from_strings(generators=[
        'x+1/2, -y, -z+3/4, +1',
        '-y+1/2, x, z+3/4, +1',
        'x+1/2, y+1/2, z+1/2, -1'
    ])

    I_P4_1p2p2_bilbao = [
        'x,y,z,+1',
        'x+1/2,-y,-z+3/4,+1',
        '-x,y+1/2,-z+1/4,+1',
        '-x+1/2,-y+1/2,z+1/2,+1',
        '-y,-x,-z,+1',
        '-y+1/2,x,z+3/4,+1',
        'y,-x+1/2,z+1/4,+1',
        'y+1/2,x+1/2,-z+1/2,+1',
        'x+1/2,y+1/2,z+1/2,-1',
        'x,-y+1/2,-z+1/4,-1',
        '-x+1/2,y,-z+3/4,-1',
        '-x,-y,z,-1',
        '-y+1/2,-x+1/2,-z+1/2,-1',
        '-y,x+1/2,z+1/4,-1',
        'y+1/2,-x,z+3/4,-1',
        'y,x,-z,-1'
    ]
    assert set(mSymOp.from_string(s) for s in I_P4_1p2p2_bilbao) == set(g for g in I_P4_1p2p2)

    # This constructor take around 70 seconds
    # P_223p205 = MSG.from_strings(generators=[
    #     'x+1/2, y+1/2, z+1/2, +1', # I centering
    #     'z, x, y, +1',    # 3_111
    #     '-x, -y, z, +1',    # 2_110
    #     '-x, -y, -z, +1',   # -1
    #     'x, y, z, -1',   # 1'
    #     'x+1/4, -z+1/4, y+3/4, -1'
    #     ])

@pytest.mark.skip(reason="Not implemented yet")
def test_subgroups():
    Imm3 = MSG.from_strings(generators=[
        'z, x, y, +1',    # 3_111
        'x+1/2, y+1/2, z+1/2, +1', # I centering
        '-x, -y, z, +1',    # 2_110
        '-x, -y, -z, +1',   # -1
        ])
    # This groups has order 48, check only orders of subgroups

    subgroups_order = [2,4,4,4,6,8,8,8,12,16,24]
    subgroups = Imm3.get_subgroups()
    assert sorted(subgroups_order) == sorted([Gsub.order for Gsub in subgroups])

def test_orbits():
    P4_32_12 = MSG.from_strings(generators=[
        '-y+1/2, x+1/2, z+3/4, +1',
        'x+1/2, -y+1/2, -z+1/4, +1',
    ])
    positions = P4_32_12.get_orbit(position=[1/4, 1/4, 0])
    positions_bilbao = [
        [1/4, 1/4, 0],
        [3/4, 1/4, 1/4],
        [1/4, 3/4, 3/4],
        [3/4, 3/4, 1/2],
    ]
    
    for pos in positions:
        positions_bilbao.remove(list(pos))

    assert len(positions_bilbao) == 0


    ### with generators
    I = MSG.from_strings(generators=['x+1/2, y+1/2, z+1/2, +1'])
    rs, gs = I.get_orbit(position=[0,0,0], return_generators=True)

    for r,g in zip(rs, gs):
        if np.allclose(r, [0,0,0]):
            assert g == mSymOp.from_string('x, y, z, +1')
        if np.allclose(r, [1/2, 1/2, 1/2]):
            assert g == mSymOp.from_string('x+1/2, y+1/2, z+1/2, +1')

    ### graphite, to check floating point accuracy with 1/3
    P_194 = MSG.from_strings(generators=[
        '-y,x-y,z, +1',
        '-x,-y,z+1/2, +1',
        'y,x,-z, +1',
        '-x,-y,-z, +1',
    ])

    positions = P_194.get_orbit(position=[1/3, 2/3, 3/4], return_generators=False)
    positions_bilbao = [
        [1/3, 2/3, 3/4],
        [2/3, 1/3, 1/4]
    ]

    if positions[0][2] == 1/4:
        positions.reverse()
    
    assert np.allclose(positions, positions_bilbao)
    
#########################################################################################
# numpy 1/2 compatibility: default integer on Windows changed from int32 to int64,
# scalar reprs changed to `np.int64(1)`, numpy 2 wheels ship different BLAS/LAPACK builds

OH_GENERATORS = ['z, x, y, +1', '-y, x, z, +1', '-x, -y, -z, +1']    # m-3m, order 48

def test_mSymOp_matrix_is_integer():
    g = mSymOp.from_string('-y, x-y, z, +1')
    assert np.issubdtype(g.matrix.dtype, np.integer)
    assert np.issubdtype((g*g).matrix.dtype, np.integer)
    assert np.issubdtype(g.inv().matrix.dtype, np.integer)

@pytest.mark.parametrize('dtype', [np.int8, np.int32, np.int64, np.float64])
def test_mSymOp_eq_hash_independent_of_matrix_dtype(dtype):
    """Equality and hash must not depend on the dtype of the matrix given: int32 and int64
    are the numpy 1 and 2 defaults on Windows.
    """
    g = mSymOp.from_string('-y, x, z+1/2, -1')
    g_dtype = mSymOp(g.matrix.astype(dtype), np.array([F(0), F(0), F(1, 2)], dtype=object), g.time_reversal)

    assert g_dtype == g
    assert hash(g_dtype) == hash(g)
    assert g_dtype.matrix.dtype == np.int64
    assert g_dtype.to_string() == g.to_string()

@pytest.mark.parametrize('xyz', ['x, y, z, +1', '-y, x-y, z+1/3, +1', 'x+1/2, -z+1/4, y+3/4, -1', '-x+y, -x, -z+5/6, -1'])
def test_mSymOp_string_roundtrip(xyz):
    g = mSymOp.from_string(xyz)
    assert g.to_string() == xyz
    assert_no_numpy_scalar_repr(repr(g))

def test_MSG_strings():
    G = MSG.from_strings(generators=OH_GENERATORS)
    for g in G:
        assert_no_numpy_scalar_repr(g.to_string())
    assert_no_numpy_scalar_repr(str(G))

def test_inversion_and_character_Oh():
    """`inversion` truncates det(matrix) with `astype(int)`: LAPACK round-off of the
    determinant below 1 would give 0, it must be exactly +-1 for every operation.
    """
    ops = list(MSG.from_strings(generators=OH_GENERATORS))

    assert len(ops) == 48
    for g in ops:
        assert g.inversion in (-1, 1)
        assert g.inversion == np.rint(np.linalg.det(g.matrix))
        assert g.character == np.trace(g.matrix)
    assert sum(g.inversion == -1 for g in ops) == 24

def test_orbit_Oh():
    """`get_orbit` uses `np.unique(..., axis=0, return_index=True)` on rounded positions"""
    G = MSG.from_strings(generators=OH_GENERATORS)

    assert len(G.get_orbit([0.1, 0.2, 0.3])) == 48
    assert len(G.get_orbit([0, 0, 0.5])) == 3
    assert len(G.get_orbit([0, 0, 0])) == 1


#########################################################################################
# Known errors start as strict xfails, named by their ID in AUDIT.md

F = Fraction
I3 = np.eye(3, dtype=int)
ZERO = np.array([F(0)] * 3, dtype=object)

def known(audit_id, why, **kwargs):
    return pytest.mark.xfail(strict=True, reason=f'AUDIT.md {audit_id}: {why}', **kwargs)

def key(g):
    '''(W, w, theta) of an operation, w exact: every w here is a multiple of 1/2**k or small.'''
    return (tuple(map(tuple, np.asarray(g.matrix).tolist())),
            tuple(F(float(x)).limit_denominator(10**6) for x in g.translation),
            g.time_reversal)

def make(W, w=(0, 0, 0), theta=1):
    '''An operation from its parts, without the reader.'''
    return mSymOp(np.array(W), np.array([F(x) for x in w], dtype=object), theta)


#########################################################################################
# Reading an operation (A23, A43, A25, A34)

READ = [
    ('x, y, z, +1', I3, (0, 0, 0), 1),
    ('x, y, z, -1', I3, (0, 0, 0), -1),
    ('1/2+x, y, z, +1', I3, (F(1, 2), 0, 0), 1),
    ('1/2-x, y, z, +1', np.diag([-1, 1, 1]), (F(1, 2), 0, 0), 1),
    ('x-1/2, y, z, +1', I3, (F(1, 2), 0, 0), 1),
    ('x+3/2, y, z, +1', I3, (F(1, 2), 0, 0), 1),
    ('x+1, y, z, +1', I3, (0, 0, 0), 1),
    ('x+1/2+1/2, y, z, +1', I3, (0, 0, 0), 1),
    ('x+1/12, y, z, +1', I3, (F(1, 12), 0, 0), 1),
    ('x, y+5/8, z, -1', I3, (0, F(5, 8), 0), -1),
    (' x + 1/2 ,y,  z ,+1 ', I3, (F(1, 2), 0, 0), 1),
    ('-y, x-y, z+1/3, +1', [[0, -1, 0], [1, -1, 0], [0, 0, 1]], (0, 0, F(1, 3)), 1),
    ('z+1/4, -y+3/4, x, -1', [[0, 0, 1], [0, -1, 0], [1, 0, 0]], (F(1, 4), F(3, 4), 0), -1),
    ('-x-2y, y, z, +1', [[-1, -2, 0], [0, 1, 0], [0, 0, 1]], (0, 0, 0), 1),
    ('-x-y-y, y, z, +1', [[-1, -2, 0], [0, 1, 0], [0, 0, 1]], (0, 0, 0), 1),
]

@pytest.mark.parametrize('text, W, w, theta', READ)
def test_read_operation(text, W, w, theta):
    '''Terms in any order, summed, the translation reduced to [0, 1) (CONV-0006: a whole cell is the same operation).'''
    g = mSymOp.from_string(text)
    assert np.array_equal(g.matrix, W)
    assert np.array_equal(g.translation, [float(x) for x in w])
    assert g.time_reversal == theta


@pytest.mark.parametrize('text, canonical', [
    ('1/2-x, y, z, +1', '-x+1/2, y, z, +1'),
    ('x-1/2, y, z, +1', 'x+1/2, y, z, +1'),
    ('x+1/12, y, z, +1', 'x+1/12, y, z, +1'),
    ('-y+x, -y, -z, -1', 'x-y, -y, -z, -1'),
])
def test_text_operation_text(text, canonical):
    g = mSymOp.from_string(text)
    assert g.to_string() == canonical
    assert mSymOp.from_string(g.to_string()) == g


REFUSED = [
    ', y, z, +1',            # empty field
    'x+, y, z, +1',          # a sign without a term
    'x1/2, y, z, +1',        # a fraction glued to a letter
    '1/2, y, z, +1',         # no coordinate: a singular matrix
    'x/0, y, z, +1',
    'x+1/0, y, z, +1',
    'x, x, z, +1',           # determinant 0 (A42)
    'x, y, z, +1, +1',       # five fields
    'x+1/2 3, y, z, +1',     # text left over
    'x, y, z, +1 0',
    'x, y, w, +1',           # other letters
    'a, b, c, +1',
    'x, y, z, +2',           # time reversal is +1 or -1
    'x+0.5, y, z, +1',       # translations are fractions
]

@pytest.mark.parametrize('text', REFUSED)
def test_refuse_operation(text):
    with pytest.raises(ValueError, match=re.escape(repr(text))):
        mSymOp.from_string(text)


def test_three_fields_say_time_reversal_is_missing():
    '''ADR-0002: three fields given to a magnetic operation say that the time reversal is missing.'''
    with pytest.raises(ValueError, match='time reversal'):
        mSymOp.from_string('x, y, z')


#########################################################################################
# A whole cell with time reversal (A21), an operation that can't change (A42)

@pytest.mark.parametrize('text', ['x+1, y, z, -1', 'x+1/2+1/2, y, z, -1', 'x, y-1, z, -1'])
def test_whole_cell_with_time_reversal_refused(text):
    '''CONV-0006: the cell keeps the moments, so a whole cell with theta = -1 comes from another cell.'''
    with pytest.raises(ValueError, match='whole cell'):
        mSymOp.from_string(text)

def test_whole_cell_with_time_reversal_refused_made_from_parts():
    with pytest.raises(ValueError, match='whole cell'):
        make(I3, (1, 0, 0), -1)

def test_time_reversal_itself_stays_valid():
    g = mSymOp.from_string('x, y, z, -1')
    assert g.time_reversal == -1
    assert g * g == mSymOp.identity()
    assert make(I3, (0, 0, 0), -1) == g


def test_operation_cannot_be_changed():
    G = MSG.from_strings(['-x, -y, -z+1/2, +1'])
    g = [g for g in G if g != mSymOp.identity()][0]
    text = g.to_string()
    with pytest.raises(ValueError):
        g.matrix[0, 0] = 1
    with pytest.raises(ValueError):
        g.translation[2] = 0
    assert g.to_string() == text

def test_singular_matrix_refused():
    with pytest.raises(ValueError, match='determinant'):
        make([[1, 0, 0], [1, 0, 0], [0, 0, 1]])

def test_no_str_property():
    assert not hasattr(mSymOp.identity(), 'str')

def test_group_from_strings():
    assert not hasattr(MSG, 'from_xyz_strings')
    assert MSG.from_strings(['-x, -y, -z, +1']).order == 2


#########################################################################################
# Exact products and inverses, finite groups (A15, A25, A34)

IA3D1P = ['x+1/2, y+1/2, z+1/2, +1', '-x+1/2, -y, z+1/2, +1', '-x, y+1/2, -z+1/2, +1', 'z, x, y, +1',
          'y+3/4, x+1/4, -z+1/4, +1', '-x, -y, -z, +1', 'x, y, z, -1']   # Ia-3d1', ITA No. 230, origin choice 1 at -1

@pytest.fixture(scope='module')
def ia3d1p():
    return MSG.from_strings(IA3D1P)

@pytest.fixture(scope='module')
def nio():
    '''NiO in the cell 2a, 2b, 2c: the reference derived by brute force, and the group from rows 2, 3, 5
    of Table 3 of Perez-Mato et al. (2015) with the three centrings of its footnote (helpers.py).'''
    sites, operations = nio_reference()
    group = MSG.from_strings([NIO_ROWS[1], NIO_ROWS[2], NIO_ROWS[4]] + NIO_CENTRINGS)
    return sites, operations, group

def test_ia3d1p(ia3d1p):
    '''48 rotations of m-3m, times the centring, times 1': 192 (ITA No. 230).'''
    oh = {tuple(map(tuple, W.tolist())) for W in oh_matrices()}
    assert ia3d1p.order == 192
    assert {key(g)[0] for g in ia3d1p} == oh
    assert sum(g.time_reversal == -1 for g in ia3d1p) == 96

def test_nio_operations(nio):
    '''AUDIT.md R-MSG, A13: 128 operations; the paper's rows, the brute force and the package agree.'''
    _, operations, group = nio
    paper = closure(parse_rows(NIO_ROWS + NIO_CENTRINGS))
    assert len(operations) == len(paper) == 128
    assert {operation_key(op) for op in operations} == set(paper)
    assert {key(g) for g in group} == set(paper)
    assert {operation_key(op) for op in parse_rows(NIO_ROWS)} <= set(paper)

def test_nio_row_7_as_printed():
    '''Row 7 as printed, -x, -y, -z, -1, with the other rows: 256 operations, with time reversal itself.'''
    rows = NIO_ROWS[:6] + [NIO_ROW_7_PRINTED] + NIO_ROWS[7:]
    paper = closure(parse_rows(rows + NIO_CENTRINGS))
    time_reversal = operation_key((I3, (0, 0, 0), -1))
    assert len(paper) == 256 and time_reversal in paper
    group = MSG.from_strings(rows + NIO_CENTRINGS)
    assert group.order == 256
    assert mSymOp.from_string('x, y, z, -1') in group.operations


def test_gdmn2o5_operations():
    '''AUDIT.md R-MSG, A13: rows 2, 3 and 5 of Table 1 of Perez-Mato et al. (2015) give its 8 operations.'''
    rows = [row for row, _ in GDMN2O5_ROWS]
    group = MSG.from_strings([rows[1], rows[2], rows[4]])
    assert group.order == 8
    assert {key(g) for g in group} == {operation_key(op) for op in parse_rows(rows)}
    assert {key(g) for g in group} == set(closure(parse_rows(rows)))
    operations = set(group)
    for a in group:
        for b in group:
            assert a * b in operations

@pytest.mark.parametrize('row, moment', GDMN2O5_ROWS)
def test_gdmn2o5_moment_column(row, moment):
    '''CONV-0006: the moment column of Table 1 is theta det(W) W m; the cell is orthorhombic, so R = W.'''
    g = mSymOp.from_string(row)
    assert np.array_equal(g.time_reversal * round(np.linalg.det(g.matrix)) * g.matrix, np.diag(moment))

@pytest.mark.parametrize('name', ['NiO', 'Ia-3d1p'])
def test_inverse_is_exact(name, nio, ia3d1p):
    group = nio[2] if name == 'NiO' else ia3d1p
    identity = mSymOp.identity()
    for g in group:
        assert g * g.inv() == identity
        assert g.inv() * g == identity
        assert np.array_equal(g.inv().matrix @ g.matrix, I3)

def integer_det(W):
    return (W[0][0] * (W[1][1] * W[2][2] - W[1][2] * W[2][1])
            - W[0][1] * (W[1][0] * W[2][2] - W[1][2] * W[2][0])
            + W[0][2] * (W[1][0] * W[2][1] - W[1][1] * W[2][0]))

def unimodular_matrices(count, largest=4, seed=0):
    '''Random integer matrices with entries up to `largest` and determinant +-1.'''
    rng = np.random.default_rng(seed)
    found = []
    while len(found) < count:
        W = rng.integers(-largest, largest + 1, size=(3, 3)).tolist()
        if integer_det(W) in (1, -1) and max(abs(x) for row in W for x in row) > 1:
            found.append(W)
    return found

def test_inverse_is_exact_for_large_entries():
    rng = np.random.default_rng(1)
    identity = mSymOp.identity()
    for W in unimodular_matrices(200):
        w = [F(int(n), 12) for n in rng.integers(0, 12, size=3)]
        g = make(W, w, int(rng.choice([1, -1])))
        assert np.array_equal(g.inv().matrix @ np.array(W), I3)
        assert g * g.inv() == identity
        assert g.inv() * g == identity


@pytest.mark.parametrize('text, order', [
    ('-y, x-y, z+1/3, +1', 3),                                              # 3_1
    ('-y, x, z+1/4, +1', 4),                                                # 4_1
    ('x-y, x, z+1/6, +1', 6),                                               # 6_1
    ('-y, x, z+1/8, +1', 8),     # 4_1 of a cell doubled along c
    ('-y, x-y, z+1/9, +1', 9),   # 3_1 of a cell tripled along c
    ('x-y, x, z+1/12, +1', 12),  # 6_1 of a cell doubled along c
])
def test_screw_axis_groups_close(text, order):
    '''A screw axis n with translation t: g^n is the translation n t, of order the denominator of n t.'''
    G = MSG.from_strings([text])
    assert G.order == order
    operations = set(G)
    for a in G:
        for b in G:
            assert a * b in operations

def test_mirror_with_entry_minus_two():
    '''The mirror normal to a, in the cell (a, a+b, c) of an orthorhombic lattice: a -> -a, a+b -> -a+b = (a+b) - 2a.'''
    g = make([[-1, -2, 0], [0, 1, 0], [0, 0, 1]])
    assert MSG([g]).order == 2

@pytest.mark.parametrize('build', [
    lambda: MSG.from_strings(['-x, y, z, +1', '-x-y, y, z, +1']),   # two mirrors that make a shear
    lambda: MSG([make([[1, 1, 0], [0, 1, 0], [0, 0, 1]])]),             # a shear
    lambda: MSG([make(I3, (F(3333, 10000), 0, 0))]),                    # 0.3333: 10 000 operations
], ids=['two mirrors', 'shear', '0.3333'])
def test_infinite_or_large_group_refused_quickly(build):
    start = time.perf_counter()
    with pytest.raises(ValueError):
        build()
    assert time.perf_counter() - start < 2


#########################################################################################
# The order of an operation (A40)

# det(W) and trace(W) fix the type of rotation (International Tables, Vol. A, Table 1.2.2.1);
# with time reversal or a translation, the order is that of the whole operation.
ORDERS = [
    ('x, y, z, +1', 1),
    ('-x, -y, z, +1', 2),
    ('-y, x-y, z, +1', 3),               # hexagonal cell
    ('-y, x, z, +1', 4),
    ('x-y, x, z, +1', 6),                # hexagonal cell
    ('-x, -y, -z, +1', 2),
    ('x, y, -z, +1', 2),
    ('y, -x+y, -z, +1', 6),              # -3
    ('y, -x, -z, +1', 4),                # -4
    ('-x+y, -x, -z, +1', 6),             # -6
    ('x, y, z, -1', 2),
    ('-y, x, z, -1', 4),
    ('-y, x-y, z, -1', 6),
    ('-x, -y, z+1/2, +1', 2),            # 2_1
    ('-y, x-y, z+1/3, +1', 3),           # 3_1
    ('x+1/2, y, z, +1', 2),
    ('x+1/2, y, z, -1', 2),
]
@pytest.mark.parametrize('text, order', ORDERS)
def test_order_of_operation(text, order):
    g = mSymOp.from_string(text)
    assert g.order == order
    power = g
    for _ in range(order - 1):
        assert power != mSymOp.identity()
        power = power * g
    assert power == mSymOp.identity()

def test_order_in_a_sheared_cell():
    assert make([[-1, -2, 0], [0, 1, 0], [0, 0, 1]]).order == 2

def test_no_symbol_HM():
    assert not hasattr(mSymOp.identity(), 'symbol_HM')


#########################################################################################
# Orbit times site symmetry is the order of the group (A39)

P1BAR = ['-x, -y, -z, +1']
P3 = ['-y, x-y, z, +1']
P4MMM = ['-y, x, z, +1', '-x, -y, -z, +1', 'x, -y, z, +1']        # order 16, ITA No. 123

SITES = [
    (P1BAR, (0.1, 0.2, 0.3), 2),
    (P1BAR, (0.5, 0, 0), 1),
    (P1BAR, (0.5, 0.5, 0.5), 1),
    (P1BAR, (F(1, 2), F(0), F(1, 2)), 1),
    (P1BAR, (1.5, -1, 2), 1),                # a whole cell off
    (P3, (0.1, 0.2, 0.3), 3),
    (P3, (0, 0, 0.3), 1),
    (P3, (1/3, 2/3, 0.25), 1),
    (P3, (2/3, 1/3, 0.25), 1),
    (P3, (F(1, 3), F(2, 3), F(1, 4)), 1),
    (P3, (-1e-17, 0, 0), 1),                 # off by 10^-17
    (P3, (1 + 1/3, -1/3, 0), 1),            # (1/3, 2/3, 0) a whole cell off
    (P4MMM, (0, 0, 0), 1),                                                  # 1a
    (P4MMM, (0.5, 0.5, 0.5), 1),             # 1d
    (P4MMM, (0, 0.5, 0), 2),                 # 2f
    (P4MMM, (0, 0.5, 0.3), 4),               # 4i
    (P4MMM, (0.2, 0, 0), 4),                                                # 4l
    (P4MMM, (0.2, 0.2, 0), 4),                                              # 4j
    (P4MMM, (0.2, 0.5, 0), 4),               # 4n
    (P4MMM, (0.1, 0.2, 0.3), 16),                                           # 16u
]

@pytest.mark.parametrize('generators, position, orbit', SITES)
def test_orbit_times_site_symmetry(generators, position, orbit):
    '''Multiplicities of Wyckoff positions from the International Tables, Vol. A (P-1, P3, P4/mmm).'''
    G = MSG.from_strings(generators)
    assert len(G.get_orbit(position)) == orbit
    assert len(G.get_point_symmetry(position)) * orbit == G.order

def test_orbit_times_site_symmetry_nio(nio):
    sites, _, group = nio
    assert len(group.get_orbit((0, 0, 0))) == len(sites) == 32
    assert len(group.get_point_symmetry((0, 0, 0))) == 128 // 32


@pytest.mark.parametrize('generators', [['-y, x, z, +1', '-x, -y, -z, +1'], ['-x, -y, -z, +1', '-y, x, z, +1']])
def test_operations_follow_the_order_of_the_generators(generators):
    '''A41: the identity first, then the generators in the order given, then their products.'''
    G = MSG.from_strings(generators)
    assert [g.to_string() for g in G.operations[:3]] == ['x, y, z, +1'] + generators

def test_same_order_in_two_processes():
    code = ("from qespace_crystallography import MSG; "
            "print([g.to_string() for g in MSG.from_strings(['-y, x, z, +1', '-x, -y, -z, +1', 'x, -y, z, +1'])])")
    runs = [subprocess.run([sys.executable, '-c', code], capture_output=True, text=True, check=True,
                           env={**os.environ, 'PYTHONHASHSEED': seed}).stdout for seed in ('1', '2')]
    assert runs[0] == runs[1]


#########################################################################################
# Anti-translations (A13), written out by hand: a cell doubled along a

DOUBLED = ['x+1/2, y, z, -1', '-x, -y, -z, +1']

def test_anti_translation_group():
    '''The anti-translation t = (1/2, 0, 0) with theta = -1, and inversion at the origin.'''
    G = MSG.from_strings(DOUBLED)
    expected = [make(I3, (0, 0, 0), 1), make(I3, (F(1, 2), 0, 0), -1),
                make(-I3, (0, 0, 0), 1), make(-I3, (F(1, 2), 0, 0), -1)]
    assert {key(g) for g in G} == {key(g) for g in expected}

@pytest.mark.parametrize('position, orbit, site_symmetry', [
    ((0, 0, 0), [(0, 0, 0), (0.5, 0, 0)], ['x, y, z, +1', '-x, -y, -z, +1']),
    ((0.25, 0, 0), [(0.25, 0, 0), (0.75, 0, 0)], ['x, y, z, +1', '-x+1/2, -y, -z, -1']),
])
def test_anti_translation_sites(position, orbit, site_symmetry):
    G = MSG.from_strings(DOUBLED)
    assert np.allclose(sorted(map(tuple, G.get_orbit(position))), orbit)
    assert {key(g) for g in G.get_point_symmetry(position)} == {key(mSymOp.from_string(s)) for s in site_symmetry}


#########################################################################################
# CONV-0006 (A37): operations in a hexagonal cell

HEXAGONAL = (3.0, 3.0, 5.0, 90, 90, 120)                          # Å, degrees; invented
P6_PRIMED = ['-y, x-y, z, +1', '-x, -y, z, -1', 'x, y, -z, -1']   # 6'/m', order 12

def test_conv_0006_order_of_composition():
    '''(g1 g2)(r) = g1(g2(r)): {W1|w1}{W2|w2} = {W1 W2 | W1 w2 + w1}, theta = theta1 theta2.'''
    G = MSG.from_strings(P6_PRIMED)
    assert G.order == 12
    r = np.array([0.1, 0.25, 0.3])
    for g1 in G:
        for g2 in G:
            g = g1 * g2
            assert np.array_equal(g.matrix, g1.matrix @ g2.matrix)
            assert np.allclose(g.translation, (g1.matrix @ g2.translation + g1.translation) % 1)
            assert g.time_reversal == g1.time_reversal * g2.time_reversal
            d = g.transform_position(r) - g1.transform_position(g2.transform_position(r))
            assert np.allclose(d - np.round(d), 0)

def test_conv_0006_metric_and_rotation():
    '''W keeps the metric, W^T G W = G; R = A W A^-1 is a rotation with det(R) = det(W).'''
    A = Lattice(HEXAGONAL).A
    G = A.T @ A
    for g in MSG.from_strings(P6_PRIMED):
        W = g.matrix
        R = A @ W @ np.linalg.inv(A)
        assert np.allclose(W.T @ G @ W, G)
        assert np.allclose(R.T @ R, np.eye(3))
        assert np.isclose(np.linalg.det(R), np.linalg.det(W))

def test_conv_0006_three_fold_is_120_degrees():
    '''-y, x-y, z takes a to b, which is 120 degrees from a about z (a along x, CONV-0004).'''
    A = Lattice(HEXAGONAL).A
    W = mSymOp.from_string('-y, x-y, z, +1').matrix
    c, s = np.cos(2 * np.pi / 3), np.sin(2 * np.pi / 3)
    assert np.allclose(A @ W @ np.linalg.inv(A), [[c, -s, 0], [s, c, 0], [0, 0, 1]])

def test_conv_0006_reciprocal_vector():
    '''h' = W^-T h, so that Q' = R Q; for the 3-fold, (1, 0, 0) goes to (-1, 1, 0), not to W h = (0, 1, 0).'''
    lattice = Lattice(HEXAGONAL)
    A = lattice.A
    for g in MSG.from_strings(P6_PRIMED):
        W = g.matrix
        R = A @ W @ np.linalg.inv(A)
        for h in [(1, 0, 0), (0, 1, 0), (1, 2, 3)]:
            assert np.allclose(lattice.hkl2xyz(np.linalg.inv(W).T @ h), R @ lattice.hkl2xyz(h))
    W = mSymOp.from_string('-y, x-y, z, +1').matrix
    assert np.allclose(np.linalg.inv(W).T @ (1, 0, 0), (-1, 1, 0))
    assert np.array_equal(W @ (1, 0, 0), (0, 1, 0))


#########################################################################################
# Exact moves (ADR-0001, AUDIT.md A15): an exact position moves exactly

def test_operation_on_rational_position_gives_rational():
    '''-y, x-y, z+1/2 on (1/3, 2/3, 1/4): (-2/3, -1/3, 3/4), in the cell (1/3, 2/3, 3/4); by hand.'''
    g = mSymOp.from_string('-y, x-y, z+1/2, -1')
    r = (F(1, 3), F(2, 3), F(1, 4))
    assert g.transform_position(r) == (F(-2, 3), F(-1, 3), F(3, 4))
    assert g.transform_position(r, to_UC=True) == (F(1, 3), F(2, 3), F(3, 4))
    assert all(type(x) is Fraction for x in g.transform_position(r))

def test_integer_position_moves_exactly():
    g = mSymOp.from_string('-x+1/4, y+1/2, -z, +1')
    assert g.transform_position((0, 1, np.int64(2))) == (F(1, 4), F(3, 2), F(-2))
    assert g.transform_position((0, 1, np.int64(2)), to_UC=True) == (F(1, 4), F(1, 2), F(0))

def test_float_position_moves_in_floats():
    g = mSymOp.from_string('-y, x-y, z+1/2, -1')
    r = g.transform_position(np.array([0.1, 0.25, 0.3]))
    assert isinstance(r, np.ndarray) and r.dtype == np.float64
    assert np.allclose(r, (-0.25, -0.15, 0.8), rtol=0, atol=1e-15)

def test_g_inverse_g_is_exact_on_a_position(nio, ia3d1p):
    '''g^-1 g r = r and g g^-1 r = r exactly, modulo a whole cell (w is reduced to [0, 1), CONV-0006),
    for the 128 operations of NiO and the 192 of Ia-3d1'.'''
    r = (F(1, 3), F(2, 7), F(5, 11))
    _, _, group = nio
    for G in (group, ia3d1p):
        for g in G:
            assert g.inv().transform_position(g.transform_position(r), to_UC=True) == r
            assert g.transform_position(g.inv().transform_position(r), to_UC=True) == r
            d = [x - y for x, y in zip(g.inv().transform_position(g.transform_position(r)), r)]
            assert all(type(x) is Fraction and x.denominator == 1 for x in d)

def test_orbit_of_exact_position_is_exact(nio):
    '''The orbit of (0, 0, 0) in NiO: 32 sites with the 16 centrings; each image W r + w exact.'''
    _, _, group = nio
    images = {g.transform_position((0, 0, 0), to_UC=True) for g in group}
    assert len(images) == 32
    assert all(type(x) is Fraction for image in images for x in image)


#########################################################################################
# Every precision from config, read at call time (AUDIT.md A45)

@known('A45', 'the largest order of a group is MAX_GROUP_ORDER in group.py')
def test_largest_group_order_from_config():
    with config.override_tolerances(max_group_order=8):
        with pytest.raises(ValueError, match='more than 8'):
            MSG.from_strings(P4MMM)                     # order 16
    assert MSG.from_strings(P4MMM).order == 16
    assert config.Tolerances().max_group_order == 1024


if __name__ == "__main__":
    # pytest.main()

    ### Quick tests
    import time
    t_start = time.time()
    P = MSG.from_strings(generators=[
        '-y, x, z, +1', # 4_001
        # 'z, x, y, +1',    # 3_111
        # 'x+1/2, y+1/2, z+1/2, +1', # I centering
        # '-x, -y, z, +1',    # 2_110
        # '-x, -y, -z, +1',   # -1
        # 'x, y, z, -1',   # 1'
        'y, x, z, +1'   # m_110
        # '-x, y, z, +1'   # m_100
        ])
    t_end = time.time()
    print()
    for g in P.operations:
        print(g)
    print(t_end-t_start, "for MSG generation")

    x = 1
    atom = np.array([x, x, 0])
    print(P.get_orbit(atom))
    print(P.get_point_symmetry(atom))
    print(P.get_point_symmetry(atom+[1,1,0.5]))

    
