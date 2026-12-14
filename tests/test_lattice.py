r"""Tests of `qespace_crystallography.lattice`

Expected values come from the lattice parameters alone or from the reference case
R-UB of `AUDIT.md`, never from the matrices of the lattice under test. The cells
are triclinic, since a cubic one hides most errors. Lengths in Å, reciprocal
lengths in 1/Å, angles in degrees.
"""
import copy
import pickle

import numpy as np
import pytest

import qespace_crystallography.config as config
from qespace_crystallography import Atom, Crystal, MSG
from qespace_crystallography.lattice import Lattice, LatticeOriented

from .helpers import assert_no_numpy_scalar_repr

# The cell of R-UB, the cell of A10, and one with three obtuse angles
CELLS = [(4, 5, 7, 85, 100, 115), (3.1, 4.7, 5.3, 81, 97, 113), (6.2, 3.3, 9.1, 104, 118, 95)]
CELL = CELLS[0]

# R-UB: o1 = (1, 1, 0), o2 = (-1, 2, 1) in CELL
O1, O2 = (1, 1, 0), (-1, 2, 1)
R_UB = np.array([[ 1.541866812,  1.107158617, 0.084070470],
                 [-0.780841855,  0.780841855, 0.191814423],
                 [ 0.295722983, -0.295722983, 0.887168948]])

NAMES = ('a', 'b', 'c', 'alpha', 'beta', 'gamma')
HKLS = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 2, -1), (-3, 1, 2), (0.5, 0, 1.25)]


#########################################################################################
# Independent calculations, from the lattice parameters alone

def metric(cell):
    '''Metric tensor of the direct lattice (Å²): the scalar products of a, b, c.'''
    a, b, c = cell[:3]
    ca, cb, cg = np.cos(np.radians(cell[3:]))
    return np.array([[a*a, a*b*cg, a*c*cb], [a*b*cg, b*b, b*c*ca], [a*c*cb, b*c*ca, c*c]])

def cell_volume(cell):
    '''Volume of the cell (Å³), International Tables formula.'''
    ca, cb, cg = np.cos(np.radians(cell[3:]))
    return np.prod(cell[:3]) * np.sqrt(1 - ca**2 - cb**2 - cg**2 + 2*ca*cb*cg)

def inverse_d_squared(cell, hkl):
    '''1/d² (1/Å²) of the planes (hkl), textbook formula of the triclinic cell.'''
    a, b, c = cell[:3]
    ca, cb, cg = np.cos(np.radians(cell[3:]))
    sa, sb, sg = np.sin(np.radians(cell[3:]))
    h, k, l = hkl
    return ((h*b*c*sa)**2 + (k*a*c*sb)**2 + (l*a*b*sg)**2
            + 2*h*k*a*b*c*c*(ca*cb - cg)
            + 2*k*l*a*a*b*c*(cb*cg - ca)
            + 2*h*l*a*b*b*c*(cg*ca - cb)) / cell_volume(cell)**2

def Q_product(cell, hkl1, hkl2):
    '''Q1·Q2 (1/Å²), by polarisation of 1/d².'''
    plus = inverse_d_squared(cell, np.add(hkl1, hkl2))
    minus = inverse_d_squared(cell, np.subtract(hkl1, hkl2))
    return (2*np.pi)**2 * (plus - minus) / 4

def angle_between(v1, v2):
    '''Angle between two Cartesian vectors, in degrees.'''
    return np.degrees(np.arccos(v1 @ v2 / np.linalg.norm(v1) / np.linalg.norm(v2)))

def close(actual, expected, scale=None):
    '''Equal within `config.tolerances.numeric`, relative to the largest expected component.'''
    scale = np.max(np.abs(expected)) if scale is None else scale
    np.testing.assert_allclose(actual, expected, rtol=0, atol=config.tolerances.numeric*scale)


#########################################################################################
# Conventions

@pytest.mark.parametrize('cell', CELLS)
def test_CONV_0001_matrices_hold_vectors_as_columns(cell):
    '''A is not symmetric, so rows in place of columns would show.'''
    lattice = Lattice(cell)
    a, b, c = lattice.A[:, 0], lattice.A[:, 1], lattice.A[:, 2]

    close([np.linalg.norm(v) for v in (a, b, c)], cell[:3])
    close(lattice.G, metric(cell))
    close(lattice.Gstar, [[Q_product(cell, q1, q2) for q2 in np.eye(3)] for q1 in np.eye(3)])
    close(lattice.uvw2xyz((1, 2, -1)), a + 2*b - c)
    close(lattice.hkl2xyz((1, 2, -1)), lattice.B[:, 0] + 2*lattice.B[:, 1] - lattice.B[:, 2])


def test_CONV_0001_rotation_turns_the_vectors():
    '''+90° about z turns x to y. The other reading, a turned frame, gives -y.'''
    turned = LatticeOriented(CELL, orientation=np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]]))

    close(turned.UA[:, 0], [0, CELL[0], 0])
    close(turned.UA.T @ turned.UA, metric(CELL))


@pytest.mark.parametrize('cell', CELLS)
def test_CONV_0002_angles_of_the_cell_in_degrees(cell):
    '''alpha between b and c, beta between a and c, gamma between a and b.'''
    a, b, c = Lattice(cell).A.T
    close([angle_between(b, c), angle_between(a, c), angle_between(a, b)], cell[3:])


@pytest.mark.parametrize('cell', CELLS)
def test_CONV_0003_reciprocal_basis_carries_2pi(cell):
    lattice = Lattice(cell)
    close(lattice.A.T @ lattice.B, 2*np.pi*np.eye(3))
    close(lattice.volume, cell_volume(cell))
    close(lattice.reciprocal_volume, (2*np.pi)**3 / cell_volume(cell))

    hkl, uvw = np.array([0.5, 0, 1.25]), np.array([0.1, 0.2, -0.7])
    close(lattice.hkl2xyz(hkl) @ lattice.uvw2xyz(uvw), 2*np.pi * (hkl @ uvw))


@pytest.mark.parametrize('cell', CELLS)
@pytest.mark.parametrize('hkl', HKLS)
def test_CONV_0003_Q_is_2pi_over_d(cell, hkl):
    lattice = Lattice(cell)
    Q = 2*np.pi * np.sqrt(inverse_d_squared(cell, hkl))

    close(lattice.get_Q(hkl), Q)
    close(np.linalg.norm(lattice.hkl2xyz(hkl)), Q)
    close(lattice.get_dspacing(hkl), 2*np.pi/Q)


@pytest.mark.parametrize('cell', CELLS)
def test_CONV_0004_crystal_frame(cell):
    '''a along +x, b in the xy plane with y > 0, c with z > 0, c* along +z.'''
    lattice = Lattice(cell)
    A, B = lattice.A, lattice.B

    close(A[:, 0], [cell[0], 0, 0])
    close(A[2, 1], 0, scale=cell[1])
    assert A[1, 1] > 0
    assert A[2, 2] > 0
    close(B[:, 2], [0, 0, 2*np.pi*np.sqrt(inverse_d_squared(cell, (0, 0, 1)))])
    close(np.linalg.det(A), cell_volume(cell))

    # b* is not along y in these cells, as the old docstrings said
    assert abs(B[2, 1]) > 0.01 * np.linalg.norm(B[:, 1])


def test_CONV_0005_reference_UB():
    '''R-UB with the signs of all components. (UB)^T UB holds for a wrong U too.'''
    mounted = LatticeOriented(CELL, orientation=(O1, O2))

    np.testing.assert_allclose(mounted.UB, R_UB, rtol=0, atol=1e-8)
    np.testing.assert_allclose(np.linalg.det(mounted.UB), 1.985345436, rtol=0, atol=1e-8)


@pytest.mark.parametrize('hkl, Q, phi, z', [
    (( 1,  1,  0),   2.649025,    0,      0),
    ((-1,  2,  1),   2.644845,   73.3792, 0),
    (( 1, -2, -1),   2.644845, -106.6208, 0),
    (( 1,  0,  0),   1.753431,  -26.8589, 0.295723),
    ((0.5, 0, 1.25), 1.539387,   -9.7579, 1.256823)])
def test_CONV_0005_reference_points(hkl, Q, phi, z):
    '''The table of R-UB; tolerances are half of its last digit.'''
    Q_sample = LatticeOriented(CELL, orientation=(O1, O2)).UB @ hkl

    np.testing.assert_allclose(np.linalg.norm(Q_sample), Q, rtol=0, atol=6e-7)
    np.testing.assert_allclose(np.degrees(np.arctan2(Q_sample[1], Q_sample[0])), phi, rtol=0, atol=6e-5)
    np.testing.assert_allclose(Q_sample[2], z, rtol=0, atol=6e-7)


def reflection_pairs(cell):
    '''Pairs (o1, o2): random, perpendicular, along axes, and o1 along -x of the crystal frame.'''
    rng = np.random.default_rng(20261214)
    pairs = list(rng.uniform(-5, 5, size=(200, 2, 3)))

    for o1, o2 in rng.uniform(-5, 5, size=(20, 2, 3)):
        # the part of o2 perpendicular to o1
        pairs.append((o1, o2 - o1 * Q_product(cell, o1, o2)/Q_product(cell, o1, o1)))

    axes = np.vstack([np.eye(3), -np.eye(3)])
    pairs += [(o1, o2) for o1 in axes for o2 in axes if abs(o1 @ o2) < 0.5]

    # Q along the direct axis a, so +x, has (h, k, l) proportional to (a·a, a·b, a·c)
    along_x = metric(cell)[0] / cell[0]**2
    pairs += [(sign*along_x, o2) for sign in (1, -1) for o2 in axes]
    return pairs


@pytest.mark.parametrize('cell', CELLS)
def test_CONV_0005_two_reflections_fix_U(cell):
    '''o1 along +x, o2 in the xy plane with y > 0, U a proper rotation.'''
    for o1, o2 in reflection_pairs(cell):
        mounted = LatticeOriented(cell, orientation=(o1, o2))
        Q1, Q2 = np.sqrt(Q_product(cell, o1, o1)), np.sqrt(Q_product(cell, o2, o2))
        x2 = Q_product(cell, o1, o2) / Q1

        close(mounted.UB @ o1, [Q1, 0, 0])
        close(mounted.UB @ o2, [x2, np.sqrt(Q2**2 - x2**2), 0], scale=Q2)
        close(mounted.U.T @ mounted.U, np.eye(3))
        close(np.linalg.det(mounted.U), 1)


def test_CONV_0005_reversed_reflections():
    '''-o1 and -o2 turn the crystal by 180° about z, -o2 alone by 180° about x.'''
    o1, o2 = np.array(O1), np.array(O2)

    both = LatticeOriented(CELL, orientation=(-o1, -o2)).UB
    np.testing.assert_allclose(both, np.diag([-1, -1, 1]) @ R_UB, rtol=0, atol=1e-8)
    second = LatticeOriented(CELL, orientation=(o1, -o2)).UB
    np.testing.assert_allclose(second, np.diag([1, -1, -1]) @ R_UB, rtol=0, atol=1e-8)


def test_CONV_0005_default_orientation():
    '''Without an orientation the sample frame is the crystal frame.'''
    mounted, lattice = LatticeOriented(CELL), Lattice(CELL)
    close(mounted.U, np.eye(3))
    close(mounted.UA, lattice.A)
    close(mounted.UB, lattice.B)


def test_CONV_0005_orientation_from_U():
    '''U turns components in the crystal frame into the sample frame, for both spaces.'''
    c, s = np.cos(np.radians(30)), np.sin(np.radians(30))
    U = np.array([[1, 0, 0], [0, c, -s], [0, s, c]]) @ np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    mounted, lattice = LatticeOriented(CELL, orientation=U), Lattice(CELL)

    close(mounted.U, U)
    close(mounted.UA, U @ lattice.A)
    close(mounted.UB, U @ lattice.B)


def test_rounded_U_keeps_the_length_of_Q():
    '''U typed with six digits is a rotation within `tolerances.geometric`; the nearest one is used.'''
    U = np.round(LatticeOriented(CELL, orientation=(O1, O2)).U, 6)
    mounted = LatticeOriented(CELL, orientation=U)

    np.testing.assert_allclose(mounted.U, U, rtol=0, atol=2e-6)
    close(mounted.U.T @ mounted.U, np.eye(3))
    close(np.linalg.norm(mounted.UB @ np.transpose(HKLS), axis=0), mounted.get_Q(HKLS))


@pytest.mark.parametrize('scale', [1e-200, 1e-3, 1e200])
def test_only_the_directions_of_the_reflections_matter(scale):
    mounted = LatticeOriented(CELL, orientation=(scale*np.array(O1), 2*np.array(O2)))
    np.testing.assert_allclose(mounted.UB, R_UB, rtol=0, atol=1e-8)


#########################################################################################
# Conversions

@pytest.mark.parametrize('cell', CELLS)
@pytest.mark.parametrize('there, back', [('uvw2xyz', 'xyz2uvw'), ('hkl2xyz', 'xyz2hkl')])
def test_round_trips(cell, there, back):
    vectors = np.random.default_rng(1).uniform(-5, 5, size=(50, 3))
    for lattice in (Lattice(cell), LatticeOriented(cell, orientation=(O1, O2))):
        close(getattr(lattice, back)(getattr(lattice, there)(vectors)), vectors)
        close(getattr(lattice, there)(getattr(lattice, back)(vectors)), vectors)


def test_xyz_is_the_crystal_frame_of_a_mounted_crystal():
    mounted, lattice = LatticeOriented(CELL, orientation=(O1, O2)), Lattice(CELL)
    for name in ('uvw2xyz', 'xyz2uvw', 'hkl2xyz', 'xyz2hkl'):
        close(getattr(mounted, name)(HKLS), getattr(lattice, name)(HKLS))


def test_sample_frame():
    '''`hkl2sample` against R-UB, `uvw2sample` through Q·r, which no frame changes.'''
    mounted = LatticeOriented(CELL, orientation=(O1, O2))
    np.testing.assert_allclose(mounted.hkl2sample(HKLS), np.array(HKLS) @ R_UB.T, rtol=0, atol=1e-8)
    assert np.max(np.abs(mounted.hkl2sample(HKLS) - mounted.hkl2xyz(HKLS))) > 0.1
    assert np.max(np.abs(mounted.uvw2sample(HKLS) - mounted.uvw2xyz(HKLS))) > 0.1

    hkl, uvw = np.random.default_rng(3).uniform(-5, 5, size=(2, 50, 3))
    phases = np.sum(mounted.hkl2sample(hkl) * mounted.uvw2sample(uvw), axis=-1)
    close(phases, 2*np.pi*np.sum(hkl*uvw, axis=-1))


@pytest.mark.parametrize('cell', CELLS)
def test_round_trips_of_the_sample_frame(cell):
    vectors = np.random.default_rng(1).uniform(-5, 5, size=(50, 3))
    mounted = LatticeOriented(cell, orientation=(O1, O2))
    for there, back in [('uvw2sample', 'sample2uvw'), ('hkl2sample', 'sample2hkl')]:
        close(getattr(mounted, back)(getattr(mounted, there)(vectors)), vectors)
        close(getattr(mounted, there)(getattr(mounted, back)(vectors)), vectors)


def test_published_moment_keeps_its_magnitude():
    '''`abc2xyz`: components along unit vectors. As (u, v, w) or as Cartesian ones |m| is wrong.'''
    m_xyz = Lattice(CELL).abc2xyz((1, 1, 0))
    gamma = np.radians(115)
    close(m_xyz, [1 + np.cos(gamma), np.sin(gamma), 0])
    np.testing.assert_allclose(np.linalg.norm(m_xyz), 1.075, rtol=0, atol=6e-4)


@pytest.mark.parametrize('cell', CELLS)
def test_abc2xyz(cell):
    '''Scalar products of m from the angles of the cell; the same for a mounted crystal and in a crystal.'''
    unit_metric = metric(cell) / np.outer(cell[:3], cell[:3])
    m_abc = np.random.default_rng(4).uniform(-5, 5, size=(20, 3))
    m_xyz = Lattice(cell).abc2xyz(m_abc)

    close(m_xyz @ m_xyz.T, m_abc @ unit_metric @ m_abc.T)
    close(Lattice(cell).xyz2uvw(m_xyz), m_abc / cell[:3])
    close(LatticeOriented(cell, orientation=(O1, O2)).abc2xyz(m_abc), m_xyz)
    close(Crystal(cell, MSG=MSG.from_xyz_strings(['x, y, z, +1']), atoms=[]).abc2xyz(m_abc), m_xyz)


def test_lengths_and_angles():
    lattice = Lattice(CELL)
    assert lattice.lengths == CELL[:3] == (lattice.a, lattice.b, lattice.c)
    assert lattice.angles == CELL[3:] == (lattice.alpha, lattice.beta, lattice.gamma)


ARRAY_METHODS = ['uvw2xyz', 'xyz2uvw', 'hkl2xyz', 'xyz2hkl', 'get_Q', 'get_dspacing',
                 'abc2xyz', 'uvw2sample', 'sample2uvw', 'hkl2sample', 'sample2hkl', 'is_in_scattering_plane']

@pytest.mark.parametrize('name', ARRAY_METHODS)
@pytest.mark.parametrize('shape', [(3,), (5, 3), (3, 3), (2, 4, 3)])
def test_arrays_point_by_point(name, shape):
    '''The last axis holds the components, any axes may come before it.'''
    method = getattr(LatticeOriented(CELL, orientation=(O1, O2)), name)
    points = np.random.default_rng(2).uniform(-3, 3, size=shape)

    result = np.asarray(method(points))
    by_point = np.array([method(p) for p in points.reshape(-1, 3)])
    assert result.shape[:len(shape)-1] == shape[:-1]
    np.testing.assert_allclose(result, by_point.reshape(result.shape), rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize('name', ARRAY_METHODS)
@pytest.mark.parametrize('shape', [(), (2,), (4,), (3, 2), (3, 1)])
def test_wrong_last_axis(name, shape):
    with pytest.raises(ValueError, match='expected shape'):
        getattr(LatticeOriented(CELL), name)(np.ones(shape))


def test_scalar_product():
    result = Lattice(CELL).get_scalar_product((1, 2, -1), HKLS)
    close(result, [Q_product(CELL, (1, 2, -1), hkl) for hkl in HKLS])


def test_make_qPath():
    path, distance = Lattice(CELL).make_qPath([(0, 0, 0), (1, 0, 0), (1, 1, 0)], [2, 2], return_Qinc=True)
    close(path[0], (0, 0, 0), scale=1)
    close(path[-1], (1, 1, 0))
    close(distance[-1], 2*np.pi*(np.sqrt(inverse_d_squared(CELL, (1, 0, 0)))
                                 + np.sqrt(inverse_d_squared(CELL, (0, 1, 0)))))


#########################################################################################
# Angles

def test_CONV_0002_scattering_angle_in_degrees():
    lattice = Lattice(CELLS[1])
    np.testing.assert_allclose(lattice.get_tth((1, 2, -1), wavelength=1.5), 64.986, rtol=0, atol=6e-4)

    sines = [1.5/2 * np.sqrt(inverse_d_squared(CELLS[1], hkl)) for hkl in HKLS]
    close(lattice.get_tth(HKLS, wavelength=1.5), 2*np.degrees(np.arcsin(sines)))
    close(lattice.scattering_angle(HKLS, wavelength=1.5), 2*np.degrees(np.arcsin(sines)))


def test_CONV_0002_angle_between_planes_in_degrees():
    v1, v2 = (1, 2, -1), HKLS[:3] + HKLS[4:]
    cosines = [Q_product(CELL, v1, v) / np.sqrt(Q_product(CELL, v1, v1)*Q_product(CELL, v, v)) for v in v2]

    close(Lattice(CELL).get_angle_between_planes(v1, v2), np.degrees(np.arccos(cosines)))


def test_angles_that_do_not_exist():
    lattice = Lattice(CELL)
    with pytest.raises(ValueError, match='reach'):
        lattice.get_tth([(1, 0, 0), (9, 0, 0)], wavelength=1.5)
    with pytest.raises(ValueError, match='wavelength'):
        lattice.get_tth((1, 0, 0), wavelength=-1.5)
    with pytest.raises(ValueError, match='zero'):
        lattice.get_angle_between_planes((1, 0, 0), (0, 0, 0))
    with pytest.raises(ValueError, match='zero'):
        lattice.get_angle_between_planes((0, 0, 0), HKLS)


@pytest.mark.parametrize('hkl', HKLS)
def test_backscattering(hkl):
    '''wavelength = 2d is the longest one that reaches the planes, whatever the rounding.'''
    d = 1/np.sqrt(inverse_d_squared(CELL, hkl))
    np.testing.assert_allclose(Lattice(CELL).get_tth(hkl, wavelength=2*d), 180, rtol=0, atol=1e-3)


@pytest.mark.parametrize('name, args', [
    ('get_tth', {'wavelength': 0.5}), ('get_angle_between_planes', {'v1': (1, 2, -1)}),
    ('get_scalar_product', {'hkl1': (1, 2, -1)})])
@pytest.mark.parametrize('shape', [(3,), (5, 3), (3, 3), (2, 4, 3)])
def test_arrays_of_angles_and_products(name, args, shape):
    last = {'get_tth': 'hkl', 'get_angle_between_planes': 'v2', 'get_scalar_product': 'hkl2'}[name]
    method = getattr(Lattice(CELL), name)
    points = np.random.default_rng(2).uniform(-3, 3, size=shape)

    result = np.asarray(method(**args, **{last: points}))
    assert result.shape == shape[:-1]
    by_point = [method(**args, **{last: p}) for p in points.reshape(-1, 3)]
    np.testing.assert_allclose(result.ravel(), by_point, rtol=1e-12)
    with pytest.raises(ValueError, match='expected shape'):
        method(**args, **{last: points[..., :2]})


#########################################################################################
# Scattering plane

@pytest.mark.parametrize('scale', [1e-3, 1, 1e3])
def test_scattering_plane(scale):
    '''|z| relative to |Q|: the length of Q does not matter. Q = 0 is in the plane.'''
    mounted = LatticeOriented(CELL, orientation=(O1, O2))
    points = scale * np.array([(1, 1, 0), (-1, 2, 1), (1, -2, -1), (0, 0, 0), (1, 0, 0), (-1, 0, 0)])

    assert mounted.is_in_scattering_plane(points).tolist() == [True]*4 + [False]*2


def test_scattering_plane_tolerance():
    '''`tolerances.geometric` is the largest |z|/|Q| in the plane, on both sides, read at call time.'''
    mounted = LatticeOriented(CELL, orientation=(O1, O2))
    points = mounted.sample2hkl([(2, 1, sign*np.sqrt(5)*ratio) for ratio in (0.9e-5, 1.1e-5) for sign in (1, -1)])

    assert mounted.is_in_scattering_plane(points).tolist() == [True, True, False, False]
    with config.override_tolerances(geometric=1e-4):
        assert mounted.is_in_scattering_plane(points).all()


#########################################################################################
# Bad input

BAD_CELLS = [
    ((4, 5, 7, 85, 100), 'six'),
    ((4, 5, 7), 'six'),
    ((4, 5, 7, 60, 60, 170), 'gamma'),
    ((4, 5, 7, 130, 120, 115), '360'),
    ((4, 5, 7, 60, 60, 120), 'gamma'),          # a, b, c in one plane
    ((4, 5, 7, 0, 100, 115), 'alpha'),
    ((4, 5, 7, 85, 180, 115), 'beta'),
    ((4, 5, 7, 85, 100, -115), 'gamma'),
    ((0, 5, 7, 85, 100, 115), 'length a '),
    ((4, -5, 7, 85, 100, 115), 'length b '),
    ((4, 5, np.nan, 85, 100, 115), 'finite'),
    ((np.inf, 5, 7, 85, 100, 115), 'finite'),
    ((4, 5, 7, 85, np.nan, 115), 'finite'),
    ((4, 5, 7, 85, 100, np.inf), 'finite'),
]

@pytest.mark.filterwarnings('ignore::RuntimeWarning')
@pytest.mark.parametrize('cell, cause', BAD_CELLS)
def test_bad_lattice_parameters(cell, cause):
    for make in (Lattice, LatticeOriented):
        with pytest.raises(ValueError, match=cause):
            make(cell)


@pytest.mark.filterwarnings('ignore::RuntimeWarning')
@pytest.mark.parametrize('orientation, cause', [
    (((1, 1, 0), (2, 2, 0)), 'parallel'),
    (((1, 1, 0), (-1, -1, 0)), 'parallel'),
    (((1, 1, 0), (1, 1, 1e-7)), 'parallel'),
    (((0, 0, 0), (1, 1, 0)), 'zero'),
    (((1, 1, 0), (0, 0, 0)), 'zero'),
    (((1, 1, 0), (np.nan, 0, 1)), 'finite'),
    (((np.inf, 1, 0), (0, 0, 1)), 'finite'),
    (np.diag([1, 1, -1]), 'rotation'),
    (-np.eye(3), 'rotation'),
    (2*np.eye(3), 'rotation'),
    ([[1, 0.1, 0], [0, 1, 0], [0, 0, 1]], 'rotation'),
    ([[1, 1e-4, 0], [-1e-4, 1, 0], [1e-4, 0, 1]], 'rotation'),
    ((0, 0, 1), 'One reflection'),
    ((1, 2), 'shape'),
    (np.ones((3, 2)), 'shape'),
    (np.ones((1, 2, 3)), 'shape'),
])
def test_bad_orientation(orientation, cause):
    with pytest.raises(ValueError, match=cause):
        LatticeOriented(CELL, orientation=orientation)


#########################################################################################
# A lattice is fixed once it is made

def make_crystal():
    inversion = MSG.from_xyz_strings(generators=['-x, -y, -z, +1'])
    return Crystal(CELL, MSG=inversion, atoms=[Atom(label='Cu', r=(0.1, 0.2, 0.3))])

LATTICES = [lambda: Lattice(CELL), lambda: LatticeOriented(CELL, orientation=(O1, O2))]

def public_values(obj):
    '''Public attributes that are not methods, copied.'''
    values = {name: getattr(obj, name) for name in dir(obj) if not name.startswith('_')}
    return {name: np.array(value) for name, value in values.items() if not callable(value)}

def assert_unchanged(obj, before):
    after = public_values(obj)
    assert after.keys() == before.keys()
    for name, value in before.items():
        assert np.array_equal(after[name], value), name


@pytest.mark.parametrize('make', LATTICES)
def test_attributes_cannot_be_set(make):
    lattice = make()
    before = public_values(lattice)
    assert set(NAMES) < set(before)
    for name, value in before.items():
        with pytest.raises(AttributeError):
            setattr(lattice, name, value)
    assert_unchanged(lattice, before)


@pytest.mark.parametrize('make', LATTICES)
def test_returned_values_cannot_change_the_lattice(make):
    lattice = make()
    before = public_values(lattice)
    for name, value in before.items():
        if value.ndim:
            with pytest.raises((TypeError, ValueError)):
                getattr(lattice, name)[0] = 99
    assert_unchanged(lattice, before)


def test_callers_input_cannot_change_the_lattice():
    cell, reflections = list(CELL), [list(O1), list(O2)]
    U = np.eye(3)
    by_reflections = LatticeOriented(cell, orientation=reflections)
    by_U = LatticeOriented(cell, orientation=U)
    before = [(repr(lattice), public_values(lattice)) for lattice in (by_reflections, by_U)]

    cell[0] = 99
    reflections[0][0] = 99
    U[0, 0] = 99
    for lattice, (text, values) in zip((by_reflections, by_U), before):
        assert repr(lattice) == text
        assert_unchanged(lattice, values)


@pytest.mark.parametrize('make', LATTICES)
@pytest.mark.parametrize('duplicate', [copy.copy, copy.deepcopy, lambda obj: pickle.loads(pickle.dumps(obj))])
def test_duplicates_are_fixed_too(make, duplicate):
    """numpy makes copied and unpickled arrays writeable again."""
    lattice = duplicate(make())
    before = public_values(lattice)
    with pytest.raises(ValueError):
        lattice.B[0, 0] = 99
    assert_unchanged(lattice, before)
    assert_unchanged(make(), before)


def test_made_writeable_again():
    """A caller who lifts the protection changes their own matrix only."""
    lattice = Lattice(CELL)
    before = public_values(lattice)
    A = lattice.A
    A.setflags(write=True)
    A[0, 0] = 99
    assert_unchanged(lattice, before)


def test_lattice_of_a_crystal_is_fixed():
    crystal = make_crystal()
    before = {name: np.array(getattr(crystal, name)) for name in NAMES + ('A', 'B', 'G', 'Gstar')}
    for name in before:
        with pytest.raises(AttributeError):
            setattr(crystal, name, 5)
    with pytest.raises(ValueError):
        crystal.A[0, 0] = 99
    assert all(np.array_equal(getattr(crystal, name), value) for name, value in before.items())


#########################################################################################
# Changed copies

@pytest.mark.parametrize('name, value', list(zip(NAMES, (4.02, 5.5, 6.9, 84, 101, 114))))
def test_replace_a_parameter(name, value):
    """Equal to a lattice made with the new value. UB follows, the original stays (A19)."""
    changed = list(CELL)
    changed[NAMES.index(name)] = value

    for make, fresh in zip(LATTICES, (Lattice(changed), LatticeOriented(changed, orientation=(O1, O2)))):
        lattice = make()
        before = public_values(lattice)
        result = lattice.replace(**{name: value})

        assert type(result) is type(lattice)
        assert_unchanged(result, public_values(fresh))
        assert_unchanged(lattice, before)
        close(result.get_Q(HKLS), [2*np.pi*np.sqrt(inverse_d_squared(changed, hkl)) for hkl in HKLS])
        if isinstance(result, LatticeOriented):
            close(np.linalg.norm(result.UB @ np.transpose(HKLS), axis=0), result.get_Q(HKLS))


def test_replace_the_orientation():
    mounted = LatticeOriented(CELL, orientation=(O1, O2))
    before = public_values(mounted)

    turned = mounted.replace(orientation=((0, 0, 1), (1, 1, 0)))
    assert_unchanged(turned, public_values(LatticeOriented(CELL, orientation=((0, 0, 1), (1, 1, 0)))))
    # None is an orientation too, not "keep the old one"
    assert_unchanged(mounted.replace(orientation=None), public_values(LatticeOriented(CELL)))
    assert_unchanged(mounted.replace(), before)
    assert_unchanged(mounted, before)


def test_replace_keeps_a_given_U():
    U = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    close(LatticeOriented(CELL, orientation=U).replace(a=8).U, U)


def test_replace_checks_the_copy():
    mounted = LatticeOriented(CELL, orientation=(O1, O2))
    with pytest.raises(ValueError, match='length a '):
        mounted.replace(a=-1)
    with pytest.raises(ValueError, match='finite'):
        mounted.replace(b=None)
    with pytest.raises(ValueError, match='parallel'):
        mounted.replace(orientation=((1, 0, 0), (2, 0, 0)))
    for lattice in (mounted, Lattice(CELL)):
        with pytest.raises(TypeError, match='aplha'):
            lattice.replace(aplha=90)
    with pytest.raises(TypeError, match='orientation'):
        Lattice(CELL).replace(orientation=(O1, O2))


def test_crystal_has_no_changed_copy():
    """Its atoms and symmetry belong to its lattice (ADR-0003)."""
    with pytest.raises(TypeError, match='new Crystal'):
        make_crystal().replace(a=5)


#########################################################################################
# numpy 1/2 compatibility: scalar reprs changed to `np.float64(1.0)`

def test_repr():
    cell = np.array(CELL, dtype=float)
    assert_no_numpy_scalar_repr(repr(Lattice(cell)))
    assert_no_numpy_scalar_repr(repr(LatticeOriented(cell, orientation=np.array([O1, O2]))))
    assert_no_numpy_scalar_repr(repr(Lattice(CELL).replace(a=np.float64(4.02))))
