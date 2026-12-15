r"""Tests of `qespace_crystallography.atom`

Objects to cover:
- `Atom`
"""
from fractions import Fraction

import numpy as np
import pytest

from qespace_crystallography import Atom, config

from .helpers import assert_no_numpy_scalar_repr


F = Fraction

def known(audit_id, why, **kwargs):
    return pytest.mark.xfail(strict=True, reason=f'AUDIT.md {audit_id}: {why}', **kwargs)


#########################################################################################
# A position is kept as written (ADR-0001; AUDIT.md A14, A16, A2): text and fractions
# exactly, a float by its shortest decimal; reduced to [0, 1) in each coordinate

READ_AS_WRITTEN = [
    (0.06975, F(6975, 100000)),              # GdMn2O5, Perez-Mato et al. (2015), Table 2
    (0.20590, F(2059, 10000)),
    (0.0004, F(4, 10000)),
    (0.33333, F(33333, 100000)),             # Mn3Sn as printed, AUDIT.md R-SN
    ('0.3333', F(3333, 10000)),
    (' 0.3333 ', F(3333, 10000)),
    ('1/3', F(1, 3)),
    (F(1, 3), F(1, 3)),
    (1/3, F(1, 3)),                          # the float of 1/3, denominator up to max_denominator
    (2/3, F(2, 3)),
    (5/12, F(5, 12)),
    (1/48, F(1, 48)),
    (1/96, F(repr(1/96))),                   # denominator above 48: its shortest decimal
    (1 - 2/3, F('0.33333333333333337')),     # not the float of 1/3
    (0.1 + 0.2, F('0.30000000000000004')),   # not the float of 3/10
    (1e-7, F(1, 10**7)),
    (np.float64(0.1), F(1, 10)),
    (np.float32(0.1), F(1, 10)),             # the shortest decimal of the float32 itself
    (np.float32(1/3), F(1, 3)),              # the float32 of 1/3
    (np.float32(0.33333334), F(1, 3)),       # the same float32
    (np.int64(1), F(0)),
    (-0.25, F(3, 4)),
    ('-1/3', F(2, 3)),
    (1.5, F(1, 2)),
]

@pytest.mark.parametrize('x, exact', READ_AS_WRITTEN)
def test_position_kept_as_written(x, exact):
    atom = Atom(r=(x, 0, 0))
    assert atom.r_uvw == (exact, 0, 0)
    assert all(type(c) is Fraction for c in atom.r_uvw)

def test_r_uvw_exact_and_r_float():
    '''r_uvw is the exact position, a tuple of Fractions; r the same as floats.'''
    atom = Atom(r=('0.3333', F(1, 3), 0.20590))
    assert atom.r_uvw == (F(3333, 10000), F(1, 3), F(2059, 10000))
    assert isinstance(atom.r_uvw, tuple)
    assert atom.r.dtype == np.float64
    assert np.array_equal(atom.r, [float(x) for x in atom.r_uvw])

@pytest.mark.parametrize('x', [np.nan, np.inf, float('-inf'), 'a third', '1/0', None])
def test_unreadable_position_refused(x):
    with pytest.raises(ValueError, match='exact'):
        Atom(r=(x, 0, 0))

def test_atoms_at_the_same_exact_position_are_equal():
    assert Atom(r=('0.5', '1/4', 0)) == Atom(r=(F(1, 2), 0.25, 0))
    assert Atom(r=('0.3333', 0, 0)) != Atom(r=(F(1, 3), 0, 0))


@pytest.mark.parametrize('largest, x, exact', [
    (12, 1/48, F(repr(1/48))),
    (12, 5/12, F(5, 12)),
    (0, 1/3, F('0.3333333333333333')),       # 0 turns the recognition off
    (0, 0.5, F(1, 2)),
    (0, '1/3', F(1, 3)),                      # text, fractions and integers are always exact
    (0, F(1, 48), F(1, 48)),
    (1, 0.33333, F(33333, 100000)),
    (10**6, 0.33333, F(33333, 100000)),       # printed decimals stay as written for any limit
    (10**6, 0.3333, F(3333, 10000)),
    (10**6, 0.06975, F(6975, 100000)),
    (10**6, 0.0004, F(4, 10000)),
])
def test_max_denominator_from_config(largest, x, exact):
    '''config.tolerances.max_denominator, read when the number is read.'''
    assert config.Tolerances().max_denominator == 48
    with config.override_tolerances(max_denominator=largest):
        assert Atom(r=(x, 0, 0)).r_uvw == (exact, 0, 0)


#########################################################################################
# Every precision from config, read at call time (AUDIT.md A45)

def test_zero_moment_from_config():
    atom = Atom(r=(0, 0, 0), m=(0, 0, 1e-6), s=1)
    assert atom.is_mag
    with config.override_tolerances(moment=1e-5):
        assert not atom.is_mag
    assert atom.is_mag



#########################################################################################
# numpy 1/2 compatibility: positions are stored as exact fractions, independent of the
# numpy scalar types of the input; scalar reprs changed to `np.float64(1.0)`;
# NEP 50 promotion keeps `np.float32` where numpy 1 promoted to `np.float64`

def test_atom_position_fractions():
    a = Atom(label='Fe', r=np.array([0.5, 1/3, 1.25]), m=(0,0,1), s=np.float64(2.5))

    assert all(type(x) is Fraction for x in a._r)
    assert a._r == (Fraction(1,2), Fraction(1,3), Fraction(1,4))
    assert a.r.dtype == np.float64

@pytest.mark.parametrize('dtype', [np.float16, np.float32, np.float64, np.longdouble])
def test_atom_position_numpy_floats(dtype):
    """`Fraction` before Python 3.14 rejects numpy floats that are not a subclass of `float`"""
    a = Atom(label='Fe', r=np.array([0.5, 0.25, 0], dtype=dtype), m=(0,0,1), s=dtype(2.5))
    assert a._r == (Fraction(1,2), Fraction(1,4), 0)
    assert a._s == Fraction(5,2)

def test_atom_position_from_numpy_arithmetic():
    """NEP 50: `np.float32(x) * 2.0` stays float32 in numpy 2, float64 in numpy 1"""
    x = np.float32(0.25) * 2.0
    a = Atom(label='Fe', r=(x, np.float32(1/3), 0), m=(0,0,1), s=2.5)
    assert a._r == (Fraction(1,2), Fraction(1,3), 0)

def test_atom_eq_hash_independent_of_input_type():
    a = Atom(label='Fe', r=(0.5, 0, 0.25), m=(0,0,1), s=2.5)
    b = Atom(label='Fe', r=np.array([1, 0, 1], dtype=np.int64)/np.array([2, 1, 4], dtype=np.int32), m=(0,0,1), s=2.5)
    c = Atom(label='Fe', r=(np.int32(0), np.int64(0), 0), m=(0,0,1), s=2.5)

    assert a == b
    assert hash(a) == hash(b)
    assert c._r == (0, 0, 0)

def test_atom_repr():
    a = Atom(label='Fe', r=(np.float64(0.5), 0, np.float64(0.1)), m=np.array([0., 0, 1]), s=np.float64(2.5))
    assert_no_numpy_scalar_repr(repr(a))
