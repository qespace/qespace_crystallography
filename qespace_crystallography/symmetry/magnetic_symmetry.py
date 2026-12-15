from fractions import Fraction
import numpy as np
import logging

from copy import deepcopy
from itertools import chain, combinations

from .group import Group
from ._seitz import SeitzOperation


from typing import Any, Callable, TypeVar, Union, TYPE_CHECKING
if TYPE_CHECKING:
    from ..crystal import Atom

T = TypeVar('T')
logger = logging.getLogger('Magnetic Symmetry')


class mSymOp(SeitzOperation):
    '''Magnetic space group symmetry operation ({W|w}, theta), CONV-0006.

    Made from its parts, `mSymOp(matrix, translation, time_reversal)`, or read from its
    text form, `mSymOp.from_string("-y+1/2, x, z+3/4, -1")`: the images of x, y, z in
    fractional coordinates, then the time reversal, +1 without and -1 with it, as in the
    magnetic CIF (`_space_group_symop_magn_operation.xyz`). Terms come in any order and are
    summed; translations are fractions, with any denominator. An operation is fixed once made.

    Attributes
    ----------
    matrix: (3, 3) int
        W, in fractional coordinates; integer entries, det W = +-1.
    translation: (3,) float
        w, in fractional coordinates, in [0, 1); held exactly.
    time_reversal: int
        theta: +1 if the operation doesn't reverse time, -1 if it does.
    inversion: int
        det W.
    character: int
        Trace of W.
    multiplicity: int
        Understood in terms of rotational part. N for which g^N=1

    Notes
    -----
    A translation by a whole cell with time reversal is refused, see `SeitzOperation`.
    '''
    _magnetic = True

    @property
    def time_reversal(self) -> int:
        '''theta: +1 if the operation doesn't reverse time, -1 if it does.'''
        return self._theta

    @property
    def multiplicity(self) -> int:
        '''Understood in terms of rotational part.
        N for which g^N=1'''
        phases = np.angle(np.linalg.eigvals(self.matrix))
        ph_fracts = [Fraction(phase/np.pi).limit_denominator(6) for phase in phases]

        return max([p.denominator for p in ph_fracts])
    
    def __lt__(self, other: 'mSymOp') -> bool:
        '''Evaluated based on descending list of conditions
        1. Time reversal
        2. If the operation involves inversion/mirror
        3. Multiplicity of the operation
        4. If operation involves translation
        '''
        # python allows comparing tuples, where each next pair of fields has descending importance
        comp_left = (-self.time_reversal, 
                     -self.inversion,
                     -self.character*self.inversion,
                     self.multiplicity,
                     np.linalg.norm(self.translation))
        
        comp_right= (-other.time_reversal, 
                     -other.inversion,
                     -other.character*other.inversion,
                     other.multiplicity,
                     np.linalg.norm(other.translation))

        return comp_left < comp_right
    
    @property
    def symbol_HM(self) -> str:
        ret = ''
        
        # Based on character:
        # +-3 is +-1
        ch = self.character
        if ch == -3:
            ret += '-1'
        elif ch == -2:
            ret += '?'
        elif ch == -1:
            ret += '?'
        elif ch == 0:
            ret += '?'
        elif ch == 1:
            ret += '?'
        elif ch == 2:
            ret += '?'
        elif ch == 3:
            ret += '1'

        if self.time_reversal:
            ret += "'"

        return ret
    
    def print(self, fields: list[str]=[]) -> str:
        if not len(fields):
            fields = ['matrix', 'translation', 'time_reversal', 
                      'inversion', 'character', 'multiplicity',
                      'symbol_HM']

        ret = '<mSymOp\n'
        for field in fields:
            if not hasattr(self, field):
                logger.warning(f'{field!r} is not a valid field of the {self.__class__.__name__!r}')

            value = self.__getattribute__(field)
            if field == 'matrix':
                value = str(self.matrix).replace('\n','')

            ret += f' {field}\t= {value!r}\n'
        
        ret += '>'
        return ret



    
    def transform_position(self, position: np.ndarray[Any], to_UC: bool=False) -> np.ndarray[Any]:
        '''Transform the `position` in crystal coordinates according to `mSymOp`.
        
        Parameters
        ----------
        position: (3,) float
            Represents a position in 3D space
        to_UC: (optional) bool
            Whether to keep the position within the unit cell.
        '''
        r_new = self.matrix @ position + self.translation
        if to_UC:
            r_new = r_new % 1

        return r_new
    
    def transform_polar_vec(self, vector: np.ndarray) -> np.ndarray[float]:
        '''Transform the `vector` of polar character (electric dipole) according to `mSymOp`.
        
        Notes
        -----
        Polar vector is invariant to time reversal and inverts on spatial inversion.
        '''
        return self.matrix @ vector
    
    def transform_axial_vec(self, vector: np.ndarray) -> np.ndarray[float]:
        '''Transform the `vector` of axial character (magnetic dipole) according to `mSymOp`.
        
        Notes
        -----
        Axial vector is invariant to spatial inversion and inverts on time reversal.
        '''
        return self.time_reversal*np.linalg.det(self.matrix)*self.matrix @ vector

    # def transform_atom(self, atom: 'Atom', to_UC: bool=False) -> 'Atom':
    #     '''Transform the position and magnetic moment of the atom
    #     according to the symmetry operation.

    #     NOT FULLY USEFUL WITHOUT LATTICE AND MIXED COORDINATES
        
    #     Parameters
    #     ----------
    #     atom: Atom
    #         Object of the transformation
    #     to_UC: bool (optional)
    #         WHether to shift the atomic position to the firsst unit cell.
    #     '''
    #     atom_new = deepcopy(atom)
    #     atom_new.r = self.transform_position(atom.r, to_UC=to_UC)
    #     atom_new.m = self.transform_axial_vec(atom.m)
    #     #TODO
    #     # aotm_new.gtensor = self.g.matrix @ atom.gtensor @ self.g.inv().matrix
    #     return atom_new

###########################################################################

class MSG(Group[mSymOp]):
    '''Magnetic Space Group'''
    _name: str
    _generators: tuple[mSymOp]
    _operations: tuple[mSymOp]


    ##############################################################################
    # Constructors
    @classmethod
    def from_strings(cls, generators: list[str]):
        '''Construct Magnetic Space Group from a list of operations in their text form,
        such as "x+1/2, -y, z, -1" (see `mSymOp`).
        
        Notes
        -----
        1. The construction takes place in real time, so for groups with large
           number of expected elements it can take seconds:
           >>> 8 seconds for Ia-3d1' with 192 operations.
        2. MSGs with time reversal translations do not seem to work as expected
        '''
        return cls(generators = [mSymOp.from_string(xyz_string) for xyz_string in generators])


    def get_point_symmetry(self, position: np.ndarray[Any]) -> list[mSymOp]:
        '''Determine the point symmetry of the `position`.

        Parameters
        ----------
        position: (3,) float
            Position in the lattice coordinates for which the point symmetry is determined.

        Returns
        -------
        point_symmetry: list[mSymOp]
            List of symmetry operations that leave the `position` unchanged.
        
        Notes
        -----
        Take a look which symmetry operations leave the `position` unchanged.
        '''
        return [g for g in self._operations 
                if np.allclose( (position-g.transform_position(position)), [0,0,0])]
    
    
    def get_orbit(self, position: np.ndarray[Any], 
                  return_generators: bool=False,
                  return_indices: bool=False) -> Union[np.ndarray, tuple[np.ndarray, list[mSymOp], list[int]]]:
        '''Get symmetry operations that generate the orbit of the Wyckoff position.
        https://dictionary.iucr.org/Crystallographic_orbit

        Parameters
        ----------
        position: (3,)
            Position in the lattice coordinates for which the orbit is generated.
        return_generators: bool, optional
            If True, return the symmetry operations generating the orbit.
        return_indices: bool, optional
            If True, return the indices of the symmetry operations generating 
            the orbit, as they are listed in the `MSG.operations`.

        Returns
        -------
        positions: (n,3), float
            Coordinates that form the orbit of the given `position`.
        generators: (n,), optional
            Symmetry elements that generate the `positions` from `position`.
        indices: (n, ), optional
            Indices of symmetry operations that generate `positions` from `position`.

        Notes
        -----
        The method finds unique positions, by comparing arrays containing floating point numbers.
        To prevent floating point inaccuracies the comparison is done until 5th decimal place.
        WHY? With implementation of fractions, that shouldn't be necessary.
        '''

        # TODO cast `positions_new` to fractions and skip rounding
        positions_new = [g.transform_position(position)%1 for g in self.operations]
        positions, id_unique = np.unique( np.around(positions_new, 5), axis=0, return_index=True)

        generators = [self.operations[n] for n in id_unique]

        ret = (positions, )
        if return_generators:
            ret += (generators, )
        if return_indices:
            ret += (id_unique, )

        if len(ret) == 1:
            ret = ret[0]

        return ret