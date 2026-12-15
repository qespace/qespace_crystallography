# Core
import warnings
from copy import deepcopy

# Typing
from typing import TYPE_CHECKING, Union

import numpy as np

if TYPE_CHECKING:
    from .atom import Atom
    from .symmetry.magnetic_symmetry import MSG, mSymOp

# Internal

from . import config
from .lattice import Lattice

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
        position: array_like
            Position of atom in the unit cell in crystal coordinates.

        Raises
        ------
        LookupError
            If there is no atom, or more than one atom found at the `position`
        '''
        position = np.array(position, dtype=self.atoms_magnetic[0].r.dtype)
        candidates = [atom._sw_id for atom in self.atoms_magnetic
                      if np.allclose(position % 1, atom.r)]
        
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
        