import numbers
from fractions import Fraction
import numpy as np
import logging

from copy import deepcopy
from itertools import chain, combinations

from .. import config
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
    order: int
        The smallest N > 0 with g^N = 1, a whole cell counting as no translation.

    Notes
    -----
    A translation by a whole cell with time reversal is refused, see `SeitzOperation`.
    '''
    _magnetic = True

    @property
    def time_reversal(self) -> int:
        '''theta: +1 if the operation doesn't reverse time, -1 if it does.'''
        return self._theta

    def __lt__(self, other: 'mSymOp') -> bool:
        '''Evaluated based on descending list of conditions
        1. Time reversal
        2. If the operation involves inversion/mirror
        3. Order of the operation
        4. If operation involves translation
        '''
        # python allows comparing tuples, where each next pair of fields has descending importance
        comp_left = (-self.time_reversal, 
                     -self.inversion,
                     -self.character*self.inversion,
                     self.order,
                     np.linalg.norm(self.translation))
        
        comp_right= (-other.time_reversal, 
                     -other.inversion,
                     -other.character*other.inversion,
                     other.order,
                     np.linalg.norm(other.translation))

        return comp_left < comp_right
    
    def print(self, fields: list[str]=[]) -> str:
        if not len(fields):
            fields = ['matrix', 'translation', 'time_reversal', 
                      'inversion', 'character', 'order']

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



    
    def transform_position(self, position, to_UC: bool=False):
        '''The image W r + w of a position r in fractional (uvw) coordinates (CONV-0006).

        Parameters
        ----------
        position: (3,) array_like
            r in fractional coordinates. Given as integers or `Fraction`s (all three), it is
            moved exactly (ADR-0001); given with a float, in floats.
        to_UC: bool, optional
            If True, reduce the image to [0, 1) in each coordinate, modulo a whole cell.

        Returns
        -------
        image: tuple of 3 Fraction, or (3,) float
            A tuple of `Fraction`s for an exact position, else a float array.
        '''
        r, exact = _as_position(position)
        image = _image(self, r, exact)
        if to_UC:
            image = _reduced(image, exact)
        return image
    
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
    '''Magnetic Space Group: the operations ({W|w}, theta) generated by `generators`.

    The operations are given in a cell that keeps the magnetic moments (CONV-0006), so
    anti-translations, a translation with theta = -1, are operations of their own. A group
    given in the parent cell or in the OG description is brought to that cell first.
    '''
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
        The group is built when it is made: about 1 s for Ia-3d1' with 192 operations.
        '''
        return cls(generators = [mSymOp.from_string(text) for text in generators])


    def get_point_symmetry(self, position: np.ndarray[Any]) -> list[mSymOp]:
        '''The operations that leave `position` in place, modulo a whole cell: its site symmetry.

        Parameters
        ----------
        position: (3,) array_like
            Position in fractional coordinates. Given as integers or `Fraction`s, it is compared
            exactly; given as floats, within `config.tolerances.geometric` in each coordinate.

        Returns
        -------
        point_symmetry: list[mSymOp]
            The operations g with g(position) = position + a whole cell, in the order of
            `self.operations`.
        '''
        r, exact = _as_position(position)
        return [g for g in self._operations if _same_site(_image(g, r, exact), r, exact)]


    def get_orbit(self, position: np.ndarray[Any],
                  return_generators: bool=False,
                  return_indices: bool=False) -> Union[np.ndarray, tuple[np.ndarray, list[mSymOp], list[int]]]:
        '''The positions symmetry-equivalent to `position`, each once, in [0, 1).
        https://dictionary.iucr.org/Crystallographic_orbit

        Parameters
        ----------
        position: (3,) array_like
            Position in fractional coordinates. Given as integers or `Fraction`s, positions are
            compared exactly; given as floats, two positions are the same if they differ by a
            whole cell within `config.tolerances.geometric` in each coordinate.
        return_generators: bool, optional
            If True, return the symmetry operations generating the orbit.
        return_indices: bool, optional
            If True, return the indices of the symmetry operations generating
            the orbit, as they are listed in the `MSG.operations`.

        Returns
        -------
        positions: (n,3), float
            Coordinates that form the orbit of the given `position`, in [0, 1), sorted.
        generators: (n,), optional
            For each position, the first operation in `self.operations` that gives it.
        indices: (n, ), optional
            Indices of those operations in `self.operations`.

        Notes
        -----
        The length of the orbit times the number of operations of `get_point_symmetry`
        is the order of the group.
        '''
        r, exact = _as_position(position)
        unique, first = [], []
        for n, g in enumerate(self._operations):
            image = _reduced(_image(g, r, exact), exact)
            if not any(_same_site(image, other, exact) for other in unique):
                unique.append(image)
                first.append(n)

        order = sorted(range(len(unique)), key=lambda i: tuple(float(x) for x in unique[i]))
        positions = np.array([[float(x) for x in unique[i]] for i in order], dtype=float).reshape(-1, 3)
        id_unique = np.array([first[i] for i in order], dtype=np.int64)
        generators = [self.operations[n] for n in id_unique]

        ret = (positions, )
        if return_generators:
            ret += (generators, )
        if return_indices:
            ret += (id_unique, )

        if len(ret) == 1:
            ret = ret[0]

        return ret


def _as_position(position) -> tuple:
    '''A position as a tuple of `Fraction`s if all its coordinates are exact, else as floats.'''
    values = list(position)
    if len(values) != 3:
        raise ValueError(f'A position has 3 fractional coordinates, got {position!r}')
    if all(isinstance(x, numbers.Rational) for x in values):
        return tuple(Fraction(int(x)) if isinstance(x, numbers.Integral) else Fraction(x) for x in values), True
    return np.array([float(x) for x in values]), False


def _image(g: mSymOp, r, exact: bool):
    '''W r + w, exactly for a position of `Fraction`s.'''
    if exact:
        return tuple(sum(W_ij * r_j for W_ij, r_j in zip(row, r)) + w_i for row, w_i in zip(g._W, g._w))
    return g.matrix @ r + g.translation


def _reduced(r, exact: bool):
    '''r modulo a whole cell, in [0, 1).'''
    if exact:
        return tuple(x % 1 for x in r)
    r = r % 1
    r[r >= 1] = 0          # a tiny negative coordinate gives 1.0 in floats
    return r


def _same_site(a, b, exact: bool) -> bool:
    '''Whether a and b differ by a whole cell: exactly, or within `tolerances.geometric` per coordinate.'''
    if exact:
        return all((x - y).denominator == 1 for x, y in zip(a, b))
    d = np.asarray(a, dtype=float) - np.asarray(b, dtype=float)
    return bool(np.all(np.abs(d - np.round(d)) <= config.tolerances.geometric))
