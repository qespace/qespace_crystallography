# Core
import itertools
import warnings
from copy import deepcopy
from decimal import Decimal, localcontext
from fractions import Fraction

# Typing
from typing import TYPE_CHECKING, Union

import numpy as np

if TYPE_CHECKING:
    from .atom import Atom
    from .symmetry.magnetic_symmetry import MSG, mSymOp

# Internal

from . import config
from .lattice import Lattice
from .symmetry.magnetic_symmetry import _as_position, _same_site

import logging
logger = logging.getLogger('Crystal')
        
class Crystal(Lattice):
    '''Crystal structure class. `Atoms` on a `Lattice` with `SpaceGroup`.

    Attributes
    ----------
    atoms_unique: list[Atoms]
        List of unique atoms generating the crystal structure.
    atoms_magnetic: list[Atoms]
        List of all magnetic atoms in the unit cell.
    atoms_all: list[Atoms]
        List of all atoms in the unit cell.

    For further list of attributes from `Lattice` see its docstring.

    Conventions
    -----------
    1. Atoms are within the first unit cell, i.e. have crystal coordinates in [0;1) range.
    2. Atoms are sorted, such that magnetic atoms are first, then the non-magnetic atoms follow.
       This is crucial for the proper indexation of the matrices required by LSW calculations.

    Notes
    -----
    TODO Generate atoms by symmetry and check that magnetic moments transform acoordingly.

    TODO IUCr tables A tab 1.3.1 with symmetry element symbols

    I am strongly worried about the stability of the generator. Meaning every time the atoms are 
    generated from symmetry, I need to be sure their order is always the same. Otherwise, 
    generation of coupling will change.
    Solutions: 
        1. [X] Sort atoms by coordinates (x,y,z) tuple sorting. This is stable AF, but not pretty.
        2. [ ] Ensure sorting of symmetry generators is stable. Pretty, but hard. How about sorting by their strings?
    '''
    _atoms_unique: tuple['Atom']
    _atoms_magnetic: tuple['Atom']
    _atoms_all: tuple['Atom']
    _MSG: 'MSG'

    def __init__(self, 
                 lattice_parameters: list[float],
                 MSG: 'MSG',
                 atoms:  list['Atom']):
        '''Construct the `Crystal` class representing the crystal (lattice and atoms)
        and its symmetry (agnetic space group).

        All atoms in the unit cell will be generated from the `atoms` parameter
        according to the symmetry of the crystal.

        Parameters
        ----------
        lattice_parameters: [a,b,c, alpha,beta,gamma]
            Lattice lengths in angstroem, lattice angles in degrees.
        MSG: `MSG`
            Magnetic space group of the crystal. Each operation keeps the metric of the
            lattice, W^T G W = G (CONV-0006).
        atoms: list[`Atoms`]
            List of unique atoms in the crystal.

        Raises
        ------
        ValueError
            If an operation of `MSG` doesn't keep the metric of the lattice: an entry of
            W^T G W - G, relative to sqrt(G_ii G_jj), is above `config.tolerances.geometric`.
            Make the lattice parameters equal where the symmetry asks for it, or give the
            lower symmetry.

        Warns
        -----
        UserWarning
            Each at most once per crystal, and logged on the logger `Crystal`:

            - an atom given within `config.tolerances.special_position` (Å) of a special
              position, a site of higher symmetry: it names the atom, the special position,
              the point of it nearest to the atom and the distance, measured with the metric.
              The atom stays where it is given (ADR-0001); give it as fractions or text, such
              as '1/3', if it is meant to lie there.
            - atoms closer to each other than `config.tolerances.min_distance` (Å), periodic
              images included: it names each pair and its distance.

            Both distances are read when the crystal is made.
        '''
        # Lattice
        super().__init__(lattice_parameters)

        # MSG, which must fit the lattice
        self._check_symmetry_fits(MSG)
        self._MSG = MSG

        atom_labels = [atom.label for atom in atoms]
        if len(set(atom_labels)) != len(atom_labels):
            # self.logger.warning('Provided atoms have non-unique labels. Adding unique suffixes to all atoms.')
            for n,atom in enumerate(atoms):
                atom.label = f'{atom.label}_{n}'

        # Should I ensure the provided list of atoms contains unique atoms? YES
        # Constructor should also check if provided magnetic moment respects the symmetry
        for atom in atoms:
            atom._gen_symop = MSG.operations[0].identity()

        self._atoms_unique = tuple(atoms)

        
        # Are atoms made above and assigned _gen_symop = id
        # going to survive with that operation?
        atoms_all = []
        for atom in self._atoms_unique:
            atoms_symmetrized = MSG.symmetrize(atom, self.transform_atom, check_attrs=['r', 'm'])
            atoms_all.extend(atoms_symmetrized)


        atoms_all = sorted(atoms_all)
        for id, atom in enumerate(atoms_all):
            atom.label += f'_{id}'

        self._atoms_all = tuple(atoms_all)

        ### atoms_magnetic
        self._atoms_magnetic = tuple(atom for atom in self.atoms_all if atom.is_mag)
        for id, atom in enumerate(self._atoms_magnetic):
            atom._sw_id = id

        self._warn_special_positions()
        self._warn_close_atoms()

    ################################################################################
    # Properties

    @property
    def atoms_unique(self) -> tuple['Atom']:
        '''List of unique atoms generating the crystal structure.'''
        return self._atoms_unique
    
    @property
    def atoms_magnetic(self) -> tuple['Atom']:
        '''List of all magnetic atoms in the unit cell.'''
        return self._atoms_magnetic
    
    @property
    def atoms_all(self) -> tuple['Atom']:
        '''List of all atoms in the unit cell.'''
        return self._atoms_all
    
    @property
    def MSG(self) -> 'MSG':
        '''Magnetic Space Group of the crystal'''
        return self._MSG
    
    ################################################################################
    # Functionalities

    def _check_symmetry_fits(self, group: 'MSG'):
        '''Raise a ValueError unless every generator of `group` keeps the metric, W^T G W = G.

        Each entry is compared with its own scale: |(W^T G W - G)_ij| / sqrt(G_ii G_jj), that is
        a relative difference of squared lengths on the diagonal and of cosines off it, so a
        long axis doesn't hide a mismatch of the short ones. The largest is compared with
        `config.tolerances.geometric`, read at call time. The generators suffice: products of
        operations that keep G keep it too.
        '''
        G = self.G
        scale = np.sqrt(np.outer(np.diag(G), np.diag(G)))
        tolerance = config.tolerances.geometric
        for g in group.generators:
            W = g.matrix
            deviation = np.max(np.abs(W.T @ G @ W - G) / scale)
            if deviation > tolerance:
                raise ValueError(
                    f'The operation {g.to_string()!r} does not fit the lattice {tuple(float(x) for x in self.lattice_parameters)}: '
                    f'an entry of W^T G W differs from the metric G by {float(deviation):.3g} relative to '
                    f'sqrt(G_ii G_jj), above the tolerance {tolerance:g} (config.tolerances.geometric). Make the '
                    'lattice parameters equal where the symmetry asks for it, or give the lower symmetry.')

    def _warn_special_positions(self):
        '''Warn once about the given atoms within `config.tolerances.special_position` of a special position.'''
        tolerance = config.tolerances.special_position
        lines = []
        for atom in self._atoms_unique:
            near = _nearest_special_position(atom.r_uvw, self._MSG, self.G, tolerance)
            if near is not None:
                site, nearest, distance = near
                where = '' if nearest == site else f', nearest at ({nearest})'
                lines.append(f'  {atom.label} at ({", ".join(_format_given(x) for x in atom.r_uvw)}): '
                             f'{distance:.3g} Å from the special position ({site}){where}')
        if lines:
            message = (f'Atoms within {tolerance:g} Å (config.tolerances.special_position) of a special position, '
                       'kept where they are given; give a position as fractions or text, such as \'1/3\', '
                       'if it is meant to lie on the special one:\n' + '\n'.join(lines))
            logger.warning(message)
            warnings.warn(message, stacklevel=3)

    def _warn_close_atoms(self):
        '''Warn once about the pairs of atoms closer than `config.tolerances.min_distance`, with periodic images.'''
        minimum = config.tolerances.min_distance
        atoms = self._atoms_all
        if len(atoms) < 2:
            return
        r_uvw = np.array([atom.r for atom in atoms])                     # (n, 3), in [0, 1)
        d_uvw = r_uvw[None, :, :] - r_uvw[:, None, :]                    # (n, n, 3), from i to j
        d_uvw -= np.round(d_uvw)                                         # in [-1/2, 1/2]
        # A vector shorter than `minimum` has |u_i| <= minimum |row i of A^-1| in each fractional coordinate
        reach = np.floor(0.5 + minimum * np.linalg.norm(np.linalg.inv(self.A), axis=1)).astype(int)
        shortest = np.full(d_uvw.shape[:2], np.inf)
        for n_uvw in itertools.product(*(range(-k, k + 1) for k in reach)):
            shortest = np.minimum(shortest, np.linalg.norm((d_uvw + n_uvw) @ self.A.T, axis=-1))
        lines = [f'  {atoms[i].label} and {atoms[j].label}: {shortest[i, j]:.3g} Å'
                 for i, j in zip(*np.nonzero(np.triu(shortest < minimum, k=1)))]
        if lines:
            message = (f'Atoms closer than the minimum distance, {minimum:g} Å (config.tolerances.min_distance), '
                       'periodic images included:\n' + '\n'.join(lines))
            logger.warning(message)
            warnings.warn(message, stacklevel=3)

    def replace(self, **changes):
        '''Not for a crystal: its atoms and symmetry belong to its lattice.

        Raises `TypeError`. Make a new `Crystal` with the changed parameters.'''
        raise TypeError('A Crystal has no changed copy, since its atoms and symmetry belong to its lattice. '
                        'Make a new Crystal.')

    # TODO atom that lives in a crystal has to have its symmetry operations saved
    def transform_atom(self, g: 'mSymOp', a: 'Atom') -> 'Atom':
        '''Transform atom `a` living in a crystal `self` by a symmetry operation `g`.

        The position moves exactly, W r + w in `Fraction`s reduced to [0, 1) (ADR-0001); the
        moment m_xyz as in CONV-0006, in floats.
        
        Notes
        -----
        Maybe define submethods of how specific fields are transformed.'''
        atom_new = deepcopy(a)

        atom_new._gen_symop = g
        atom_new.r = g.transform_position(a.r_uvw, to_UC=True)        # exact, ADR-0001
        atom_new.m = self.uvw2xyz(g.transform_axial_vec(self.xyz2uvw(a.m)))
        # aotm_new.gtensor = self.g.matrix @ atom.gtensor @ self.g.inv().matrix

        return atom_new

    def get_atomic_distances(self, dmax: float=8, dmin: float=-1):
        '''Make a list of interatomic distances in the range `dmin < d < dmax`.
        
        Returns
        -------
        np.ndarray: bond_dtype.names = ['dd', 'd_xyz', 'd_uvw', 'i', 'j', 'n_uvw']
            List of bonds.

        '''

        nx_max, ny_max, nz_max = np.floor(dmax / np.array(self.lattice_parameters[:3]))
        Nx = np.arange(-nx_max-1, nx_max+1)
        Ny = np.arange(-ny_max-1, ny_max+1)
        Nz = np.arange(-nz_max-1, nz_max+1)

        Ngrids = np.meshgrid(Nx,Ny,Nz)                      # each of 3 has shape (len Nx, len Ny, len Nz)
        Ngrid_uvw = np.stack(Ngrids, axis=-1)               # shape (len Nx, len Ny, len Nz, 3)
        UC = Ngrid_uvw.reshape(len(Nx)*len(Ny)*len(Nz), 3)  # flatten to (prod Ni, k)
        
        cl_dtype = [('dd', 'f4'), ('d_xyz', 'f4', (3,)), ('d_uvw', 'i', (3,)), ('id1', 'i'), ('id2', 'i'), ('n_uvw', 'i', (3,))]
        clens = []
        for i, atom1 in enumerate(self.atoms_all):
            for n_uvw in UC:
                # print(n_UC)
                for j, atom2 in enumerate(self.atoms_all):
                    # if j <= i:
                    #     continue
                    d_uvw = atom2.r + n_uvw - atom1.r
                    d_xyz = self.uvw2xyz(d_uvw)
                    dd = np.linalg.norm(d_xyz)
                    if dd < dmax and dd > dmin:
                        clens.append( (dd, d_xyz, d_uvw, i,j, n_uvw) )

        # print(f'd = {dd:.5f} A, d_uvw = {d_uvw}, d_xyz = {d_xyz}')
        # print('\t', atom1)
        # print('\t', atom2)

        clens = np.array(clens, dtype=cl_dtype)
        id_sorting = np.argsort(clens, order=['dd'])

        return clens[id_sorting]
    
    def get_magatom_id(self, position: np.ndarray) -> int:
        '''Find the index of the potential magnetic atom at `position`.
        The integer part of the position, i.e. allocation to specific unit cell, is ignored.
        
        Parameters
        ----------
        position: (3,) array_like
            Position in fractional (uvw) coordinates. Given as integers or `Fraction`s, it is
            compared exactly with `Atom.r_uvw`; given as floats, within
            `config.tolerances.geometric` in each coordinate, read at call time.

        Raises
        ------
        LookupError
            If there is no atom, or more than one atom found at the `position`
        '''
        r, exact = _as_position(position)
        candidates = [atom._sw_id for atom in self.atoms_magnetic
                      if _same_site(atom.r_uvw if exact else atom.r, r, exact)]
        
        if not len(candidates) == 1:
            raise LookupError(f'No atom around {position!r} within the accuracy')

        return candidates[0]

    def represent_tensor(self, atom: 'Atom', tensor='aniso'):
        '''
        Former: get_transform
        Transform a tensor into ??? for `aniso` it would take inverse matrix, for `gtensor` does nothing?
        '''
        if tensor=="aniso":
            mat = self.aniso
        else:
            mat = self.gtensor
        # diagonalise so can normalise eigenvalues 
        evals, evecs = np.linalg.eig(mat)
        if not evals.all():
            warnings.warn(f"Singular {tensor} matrix on atom {self.label}")
            return np.zeros(mat.shape)  # transform will be ignored
        else:
            if tensor=="aniso":
                # take inverse of eigenvals as large number should produce a small axis
                evals = 1/evals
            # scale such that max eigval is 1
            evals = evals/np.max(abs(evals))
            return evecs @ np.diag(evals) @ np.linalg.inv(evecs)
        
    def __repr__(self):
        rr = f'Crystal(,\n'
        rr += f'  atoms=['
        for atom in self.atoms_all:
            rr += '\n\t' + atom.__repr__()

        return rr + '\n\t])'


################################################################################
# Special positions, in exact arithmetic where the group fixes them (ADR-0001)

_IDENTITY = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def _solve_exact(rows, rhs, order=(0, 1, 2)):
    '''All p with rows p = rhs, in Fractions: (p0, pivots, free, R), or None if there is none.

    Gauss-Jordan elimination over the columns in `order`. p0 is the solution with the free
    coordinates 0; a pivot coordinate j of row i is p0_j - sum_f R[i][f] p_f over the free f.
    '''
    m = [[Fraction(x) for x in row] + [Fraction(b)] for row, b in zip(rows, rhs)]
    pivots, top = [], 0
    for c in order:
        i = next((i for i in range(top, len(m)) if m[i][c] != 0), None)
        if i is None:
            continue
        m[top], m[i] = m[i], m[top]
        m[top] = [x / m[top][c] for x in m[top]]
        for k in range(len(m)):
            if k != top and m[k][c] != 0:
                f = m[k][c]
                m[k] = [a - f * b for a, b in zip(m[k], m[top])]
        pivots.append(c)
        top += 1
    if any(row[3] != 0 for row in m[top:]):
        return None
    p0 = [Fraction(0)] * 3
    for i, c in enumerate(pivots):
        p0[c] = m[i][3]
    free = [c for c in range(3) if c not in pivots]
    return p0, pivots, free, m[:top]


def _fixed_set(g, r):
    '''The points p near r with g(p) = p + n, n the whole cell nearest to g(r) - r: (W - I) p = n - w.'''
    W, w = g._W, g._w
    image = [sum(W[i][j] * r[j] for j in range(3)) + w[i] for i in range(3)]
    rows = [[W[i][j] - (i == j) for j in range(3)] for i in range(3)]
    rhs = [round(image[i] - r[i]) - w[i] for i in range(3)]
    return rows, rhs


def _project(r, solution, G):
    '''The point of the solution set nearest to r in the metric G (Å^2), and the distance in Å.

    Coordinates that the set fixes stay exact `Fraction`s; the others are floats.'''
    p0, pivots, free, R = solution
    K = np.zeros((3, len(free)))
    for k, f in enumerate(free):
        K[f, k] = 1
        for i, c in enumerate(pivots):
            K[c, k] = -float(R[i][f])
    delta = np.array([float(p - x) for p, x in zip(p0, r)])
    if free:
        t = -np.linalg.solve(K.T @ G @ K, K.T @ G @ delta)
        delta = delta + K @ t
    nearest = [p0[j] if not np.any(K[j]) else float(r[j]) + delta[j] for j in range(3)]
    return nearest, float(np.sqrt(max(delta @ G @ delta, 0.0)))


def _nearest_special_position(r, group, G, tolerance):
    '''The special position near the exact position r, if r is within `tolerance` (Å) of it but not on it.

    Each operation g with W != 1 fixes a set of points, (W - I) p = n - w. Those within
    `tolerance` of r are intersected, nearest first while they meet, in exact arithmetic;
    that is the special position. Returns (its text, the text of its point nearest to r,
    the distance in Å), or None if r is on every such set already or near none.
    '''
    near = []
    for g in group.operations:
        if g._W == _IDENTITY:
            continue
        rows, rhs = _fixed_set(g, r)
        if all(sum(a * x for a, x in zip(row, r)) == b for row, b in zip(rows, rhs)):
            near.append((0.0, rows, rhs))
            continue
        solution = _solve_exact(rows, rhs)
        if solution is not None:
            distance = _project(r, solution, G)[1]
            if distance <= tolerance:
                near.append((distance, rows, rhs))
    if all(distance == 0 for distance, _, _ in near):
        return None
    rows, rhs = [], []
    for _, more_rows, more_rhs in sorted(near, key=lambda item: item[0]):
        if _solve_exact(rows + more_rows, rhs + more_rhs) is not None:
            rows, rhs = rows + more_rows, rhs + more_rhs
    nearest, distance = _project(r, _solve_exact(rows, rhs), G)
    site = _format_site(rows, rhs)
    return site, ', '.join(_format_point(x) for x in nearest), distance


def _format_site(rows, rhs) -> str:
    '''A special position as text, such as (2y, y, 1/4) or (1/3, 2/3, z), modulo a whole cell.

    The free coordinates are the letters; the column order is the first that gives integer factors.'''
    orders = [(2, 1, 0), (0, 1, 2), (1, 2, 0), (2, 0, 1), (0, 2, 1), (1, 0, 2)]
    solutions = [_solve_exact(rows, rhs, order) for order in orders]
    integer = [s for s in solutions if all(x.denominator == 1 for row in s[3] for x in row[:3])]
    p0, pivots, free, R = (integer or solutions)[0]
    fields = ['xyz'[j] for j in range(3)]
    for i, c in enumerate(pivots):
        field = ''
        for f in free:
            factor = -R[i][f]
            if factor:
                size = '' if abs(factor) == 1 else str(abs(factor))
                field += ('+' if factor > 0 else '-') + size + 'xyz'[f]
        constant = p0[c] % 1
        if constant or not field:
            field += f'+{constant}' if field else str(constant)
        fields[c] = field[1:] if field.startswith('+') else field
    return ', '.join(fields)


def _format_point(x) -> str:
    '''An exact coordinate as a fraction in [0, 1), a float coordinate with 6 digits, in [0, 1).'''
    if isinstance(x, Fraction):
        return str(x % 1)
    return f'{float(x) % 1:.6g}'


def _format_given(x: Fraction) -> str:
    '''A given coordinate as written: a decimal if it has one, else a fraction.'''
    d = x.denominator
    for p in (2, 5):
        while d % p == 0:
            d //= p
    if d != 1:
        return str(x)
    with localcontext() as context:
        context.prec = len(str(x.numerator)) + len(str(x.denominator)) + 2
        return format(Decimal(x.numerator) / Decimal(x.denominator), 'f')
