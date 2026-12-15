r"""Tests of `qespace_crystallography.symmetry.crystall_space_group`

Objects to cover:
- `cSymOp`
- `SG`
"""
import re
from fractions import Fraction

import numpy as np
import pytest

from qespace_crystallography.symmetry.crystall_space_group import cSymOp, SG
from qespace_crystallography.symmetry.magnetic_symmetry import mSymOp

from ..helpers import assert_no_numpy_scalar_repr


#########################################################################################
# Reading an operation: the same reader and rule as for magnetic operations (A23, A43, A25)

F = Fraction
I3 = np.eye(3, dtype=int)

def known(audit_id, why, **kwargs):
    return pytest.mark.xfail(strict=True, reason=f'AUDIT.md {audit_id}: {why}', **kwargs)

@pytest.mark.parametrize('text, W, w', [
    ('x, y, z', I3, (0, 0, 0)),
    pytest.param('1/2+x, y, z', I3, (F(1, 2), 0, 0), marks=known('A23', 'a leading translation is lost')),
    pytest.param('1/2-x, y, z', np.diag([-1, 1, 1]), (F(1, 2), 0, 0), marks=known('A23', 'IndexError')),
    pytest.param('x-1/2, y, z', I3, (F(1, 2), 0, 0), marks=known('A43', 'not reduced to one cell')),
    pytest.param('x+3/2, y, z', I3, (F(1, 2), 0, 0), marks=known('A43', 'not reduced to one cell')),
    pytest.param('x+1/12, y, z', I3, (F(1, 12), 0, 0), marks=known('A25', 'denominators above 6')),
    ('-y, x-y, z+1/3', [[0, -1, 0], [1, -1, 0], [0, 0, 1]], (0, 0, F(1, 3))),
])
def test_read_operation(text, W, w):
    g = cSymOp.from_string(text)
    assert np.array_equal(g.matrix, W)
    assert np.array_equal(g.translation, [float(x) for x in w])

@pytest.mark.parametrize('text', [
    pytest.param(text, marks=known('A23', 'refused without naming the string, or accepted'))
    for text in ['x, y, z, +1', ', y, z', 'x, y', 'x, x, z']] + ['x, y, w'])
def test_refuse_operation(text):
    with pytest.raises(ValueError, match=re.escape(repr(text))):
        cSymOp.from_string(text)

@pytest.mark.parametrize('text', ['x+3/2, -y, z-1/4', '-x+y, -x, -z+5/6', 'z, x, y'])
def test_same_rule_as_magnetic(text):
    expected = mSymOp.from_string(text + ', +1').to_string()
    if 'x+3/2' in text:
        pytest.xfail('AUDIT.md A43: not reduced to one cell')   # checked strictly in test_read_operation
    assert cSymOp.from_string(text).to_string() + ', +1' == expected


#########################################################################################
# numpy 1/2 compatibility: default integer on Windows changed from int32 to int64,
# scalar reprs changed to `np.int64(1)`

@pytest.mark.parametrize('dtype', [np.int8, np.int32, np.int64, np.float64])
def test_cSymOp_eq_hash_independent_of_matrix_dtype(dtype):
    g = cSymOp.from_string('-y, x-y, z+1/3')
    g_dtype = cSymOp(g._matrix.astype(dtype), g._translation)

    assert g_dtype == g
    assert hash(g_dtype) == hash(g)
    assert g_dtype._matrix.dtype == np.int64

def test_SG_strings():
    """Strings feed `cSymOp.__hash__`, so they must not depend on the numpy version"""
    G = SG.from_xyz_strings(['x-y,x,z', '-x,-y,-z'])

    assert sorted(g.to_string() for g in G) == [
        '-x+y, -x, -z', '-x+y, -x, z', '-x, -y, -z', '-x, -y, z', '-y, x-y, -z', '-y, x-y, z',
        'x, y, -z', 'x, y, z', 'x-y, x, -z', 'x-y, x, z', 'y, -x+y, -z', 'y, -x+y, z']
    for g in G:
        assert_no_numpy_scalar_repr(repr(g))
    assert_no_numpy_scalar_repr(str(G))
