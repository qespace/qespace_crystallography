import logging

from .group import Group
from ._seitz import SeitzOperation


from typing import TYPE_CHECKING
if TYPE_CHECKING:
    from ..crystal import Atom


logger = logging.getLogger('CrystallographicSymmetry')

class cSymOp(SeitzOperation):
    '''Crystallographic space group symmetry operation {W|w}, without time reversal.

    Made from its parts, `cSymOp(matrix, translation)`, or read from its text form,
    `cSymOp.from_string("-y+1/2, x, z+3/4")`: the images of x, y, z in fractional
    coordinates. It is read and reduced by the same rules as `mSymOp`. An operation is
    fixed once made.

    Attributes
    ----------
    matrix: (3, 3) int
        W, in fractional coordinates; integer entries, det W = +-1.
    translation: (3,) float
        w, in fractional coordinates, in [0, 1); held exactly.
    inversion: int
        det W.
    character: int
        Trace of W.
    '''
    _magnetic = False

    def __init__(self, matrix, translation):
        super().__init__(matrix, translation, 1)

    @classmethod
    def _make(cls, W, w, theta):
        return cls(W, w)

    def transform_atom(self, atom: 'Atom'):
        pass


class SG(Group):
    def __init__(self, generators: list['cSymOp'], name: str='SG'):
        
        super().__init__(generators=generators, name=name)

    ##############################################################################
    # Constructors
    @classmethod
    def from_strings(cls, generators: list[str]):
        '''Construct Crystallographic Space Group from a list of operations in their
        text form, such as "-x, y+1/2, -z" (see `cSymOp`).

        Notes
        -----
        The construction takes place in real time, so for groups with large
        number of expected elements it can take seconds.
        '''
        return cls(generators = [cSymOp.from_string(text) for text in generators])
