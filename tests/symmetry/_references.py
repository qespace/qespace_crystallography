'''Reference groups for the tests of symmetry, from a paper and by brute force, independent of the package.'''
import numpy as np


# Two magnetic groups with anti-translations (AUDIT.md R-MSG): J. M. Perez-Mato et al.,
# Annu. Rev. Mater. Res. 45, 217 (2015), DOI 10.1146/annurev-matsci-070214-021008.

# Table 1: GdMn2O5, P_aca2_1 (#29.104), cell (2a, b, c) of the parent Pbam. Each row is the
# operation and the image of the moment (m_x, m_y, m_z) as signs; the cell is orthorhombic, so
# components along a, b, c and x, y, z are the same.
GDMN2O5_ROWS = [
    ('x, y, z, +1', (1, 1, 1)),
    ('-x+3/4, y+1/2, -z, +1', (-1, 1, -1)),
    ('-x+1/4, y+1/2, z, +1', (1, -1, -1)),
    ('x+1/2, y, -z, +1', (-1, -1, 1)),
    ('x+1/2, y, z, -1', (-1, -1, -1)),
    ('-x+1/4, y+1/2, -z, -1', (1, -1, 1)),
    ('-x+3/4, y+1/2, z, -1', (-1, 1, 1)),
    ('x, y, -z, -1', (1, 1, -1)),
]

# Table 3: NiO, C_c2/c (#15.90), cell (2a, 2b, 2c) of the parent Fm-3m. Row 7 as the paper
# prints it; its Seitz symbol {-1' | 0, 0, 1/2}, the product of rows 3 and 5, gives the corrected one.
NIO_ROWS = ['x, y, z, +1', '-y, -x, -z+1/2, +1', '-x, -y, -z, +1', 'y, x, z+1/2, +1',
            'x, y, z+1/2, -1', '-y, -x, -z, -1', '-x, -y, -z+1/2, -1', 'y, x, z, -1']
NIO_ROW_7_PRINTED = '-x, -y, -z, -1'
NIO_CENTRINGS = ['x+1/4, y+3/4, z, +1', 'x+1/4, y, z+3/4, +1', 'x, y+1/4, z+3/4, +1']   # 16 translations


def parse_rows(rows):
    '''(W, w, theta) of operations in their text form, read by plain string handling, not by the package.

    Accepts only what the rows above use: terms +-x, +-y, +-z and one positive fraction p/q per field.
    '''
    from fractions import Fraction

    operations = []
    for row in rows:
        *fields, theta = [part.strip() for part in row.split(',')]
        W, w = np.zeros((3, 3), dtype=int), []
        for i, field in enumerate(fields):
            translation = Fraction(0)
            for term in field.replace('-', '+-').split('+'):
                if term.lstrip('-') in ('x', 'y', 'z'):
                    W[i, 'xyz'.index(term.lstrip('-'))] = -1 if term.startswith('-') else 1
                elif term:
                    translation += Fraction(term)
            w.append(translation % 1)
        operations.append((W, tuple(w), int(theta)))
    return operations


def operation_key(op):
    '''A hashable (W, w, theta).'''
    from fractions import Fraction
    W, w, theta = op
    return (tuple(map(tuple, np.asarray(W).tolist())), tuple(Fraction(x) for x in w), int(theta))


def closure(generators):
    '''Every product of the (W, w, theta) `generators`, w modulo a whole cell.

    Plain Python, independent of the package. Returns a dict from `operation_key` to (W, w, theta).
    '''
    from fractions import Fraction

    def product(a, b):
        W = np.asarray(a[0]) @ np.asarray(b[0])
        w = tuple((sum(int(a[0][i][j]) * b[1][j] for j in range(3)) + a[1][i]) % 1 for i in range(3))
        return (W, w, a[2] * b[2])

    identity = (np.eye(3, dtype=int), (Fraction(0),) * 3, 1)
    found = {operation_key(identity): identity}
    frontier = [identity]
    while frontier:
        new = []
        for x in frontier:
            for g in generators:
                y = product(x, g)
                if operation_key(y) not in found:
                    found[operation_key(y)] = y
                    new.append(y)
        frontier = new
    return found


def oh_matrices():
    '''The 48 signed permutation matrices of m-3m, as integer arrays.'''
    from itertools import permutations, product

    matrices = []
    for perm in permutations(range(3)):
        for signs in product((1, -1), repeat=3):
            W = np.zeros((3, 3), dtype=int)
            for i in range(3):
                W[i, perm[i]] = signs[i]
            matrices.append(W)
    return matrices


def nio_reference():
    '''Magnetic structure and group of NiO, derived by brute force, without the package.

    From AUDIT.md, R-MSG: Ni of Fm-3m at the origin, in the cell 2a, 2b, 2c of the cubic
    parent; every moment is +-(1, 1, -2), with the sign of cos(2 pi k.r) for
    k = (1/2, 1/2, 1/2) of the parent and r in parent coordinates. The cubic cell keeps
    a along x, so the moment is Cartesian and R = W.

    The group is every ({W|w}, theta) with W of m-3m, w a translation of the parent F
    lattice (the Ni sites, since Ni is at the origin) and theta = +-1 that takes every Ni
    to a Ni with the moment theta det(W) W m (CONV-0006).

    Returns
    -------
    sites: dict[tuple[Fraction, Fraction, Fraction], np.ndarray]
        Ni positions in the magnetic cell, in [0, 1), to their moments (Cartesian, mu_B).
    operations: list[tuple[np.ndarray, tuple[Fraction, ...], int]]
        (W, w, theta) of the group, w in [0, 1).
    '''
    from fractions import Fraction
    from itertools import product

    half = Fraction(1, 2)
    centrings = [(0, 0, 0), (0, half, half), (half, 0, half), (half, half, 0)]
    sites = {}
    for cell in product(range(2), repeat=3):
        for centring in centrings:
            r_parent = tuple(Fraction(n) + c for n, c in zip(cell, centring))
            r_magnetic = tuple((x / 2) % 1 for x in r_parent)
            sign = 1 if sum(r_parent) % 2 == 0 else -1
            sites[r_magnetic] = sign * np.array([1, 1, -2])

    operations = []
    for W in oh_matrices():
        det = round(np.linalg.det(W))
        for w in sites:
            for theta in (1, -1):
                for r, m in sites.items():
                    r_new = tuple((sum(int(W[i, j]) * r[j] for j in range(3)) + w[i]) % 1 for i in range(3))
                    if r_new not in sites or not np.array_equal(sites[r_new], theta * det * W @ m):
                        break
                else:
                    operations.append((W, w, theta))
    return sites, operations
