from copy import deepcopy
import numpy as np

from ..atom import Atom

from typing import TYPE_CHECKING
if TYPE_CHECKING:
    from ..symmetry.magnetic_symmetry import mSymOp
    from ..crystal import Crystal

def transform_atom(g: 'mSymOp', a: 'Atom', crystal: 'Crystal'):
    atom_new = deepcopy(a)
    atom_new.r = g.transform_position(a.r, to_UC=True)

    return atom_new