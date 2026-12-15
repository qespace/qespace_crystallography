# Core
import numbers
from decimal import Decimal
from fractions import Fraction
from typing import Sequence

import numpy as np

# Typing
# from typing import Dict, Union, TYPE_CHECKING
# if TYPE_CHECKING:
#     from .magnetic_symmetry import MSG
# Internal
from . import config
from .databases import atom_data, color_data
from .utils.arrays import ensure_shape


def _small_fraction(x):
    '''p/q if the float `x` is bit for bit the float of p/q in its own type, with the smallest
    q <= `config.tolerances.max_denominator`, read now; else None.'''
    largest = int(config.tolerances.max_denominator)
    kind = type(x) if isinstance(x, np.floating) else float
    value = kind(x)
    if largest < 1 or not np.isfinite(value):
        return None
    exact = Fraction(*value.as_integer_ratio())
    with np.errstate(all='ignore'):
        for q in range(1, largest + 1):
            p = round(exact * q)
            if kind(p) / kind(q) == value:
                return Fraction(p, q)
    return None


def _to_fraction(x) -> Fraction:
    '''The number `x` exactly, as it is written (ADR-0001).

    Integers, `Fraction`s and `Decimal`s are kept exactly; text, such as '0.3333' or
    '1/3', is read exactly. A float that is bit for bit the float of a fraction p/q in
    its own type, with q up to `config.tolerances.max_denominator` (default 48, read
    now), is read as p/q: the float 1/3 is 1/3, `np.float32(1/3)` too. Any other float
    is read by its shortest decimal, the shortest text that gives the same float back
    in its own type: 0.33333 is 33333/100000, 1 - 2/3 is 0.33333333333333337, and
    `np.float32(0.1)` is 1/10. No other limit on the denominator.

    Raises
    ------
    ValueError
        If `x` isn't a finite number or the text of one; the message names `x`.
    '''
    try:
        if isinstance(x, numbers.Integral):
            return Fraction(int(x))
        if isinstance(x, numbers.Rational):
            return Fraction(x.numerator, x.denominator)
        if isinstance(x, (str, Decimal)):
            return Fraction(x.strip() if isinstance(x, str) else x)
        small = _small_fraction(x)
        if small is not None:
            return small
        if isinstance(x, np.floating):
            return Fraction(np.format_float_positional(x, unique=True, trim='-'))
        return Fraction(float.__repr__(float(x)))
    except (ValueError, TypeError, OverflowError, ZeroDivisionError, ArithmeticError) as error:
        raise ValueError(f'{x!r} can\'t be read as an exact number, such as 0.25, "1/3" or Fraction(1, 3): '
                         f'{error}') from None

import logging
logger = logging.getLogger('Atom')

class Atom:
    '''
    Stores informations about the atom.

    Attributes
    ----------
        r: (3,) float
            Position in fractional (uvw) coordinates, in [0, 1), as floats; held exactly.
        r_uvw: tuple[Fraction]
            The same position exactly, as three `Fraction`s in [0, 1).
        m: np.ndarray = np.zeros((3))
            Direction of the magnetic moment in cartesian (xyz) coordinates.
        s: float = 0
            Spin number, int of half-int.
            
        g_tensor: np.ndarray = None
            Matrix representing the magnetic g-tensor.
        aniso_mat: np.ndarray = None
            Matrix representing the anisotropic displacement parameters.

        label: str = 'atom'
            Label, suggested format is `ElementSymbol_x`, that allows automaitc detection of
            `self.element_symbol` field.
        element_symbol: str = None
            Element symbol.

        color: str = None
            Color of the atom, used for plotting.
        radius: float = 0
            Radius of the atom, determined from `self.element_symbol`, used for plotting, 
        spin_scale: float = 1
            Scale of the magnetic moment. used for plotting.

        _is_mag: bool = False
            Helper flag set by non-zero `self.m` and `self.s` values.

    Notes
    -----
    - I see no better convention than the mixed notation for r_uvw and m_xyz.
    - The position is kept as it is given (ADR-0001): text and fractions exactly; a float
      that is exactly the float of a fraction with a denominator up to
      `config.tolerances.max_denominator` (48) as that fraction, so the float 1/3 is 1/3;
      any other float by its shortest decimal, so 0.33333 is 33333/100000 and 1 - 2/3 is
      0.33333333333333337. Text, such as '1/3', is never in doubt. Each coordinate is
      reduced to [0, 1), exactly, as the position is periodic.
    - Sorting is based on the position only. So the mixed occupation of the site is not implemented.

    '''

    # Physical properties
    _r: tuple[Fraction]
    _m: np.ndarray[float]
    _s: float
    g_tensor: np.ndarray = None
    aniso_mat: np.ndarray = None
    occupation: float = 1
    # is_mag: bool = False

    # Indexing/naming
    _sw_id: int = None
    label: str = 'atom'
    element_symbol: str = None

    # Plotting
    radius: float = 0
    spin_scale: float = 1
    color: np.ndarray[int] = None

    def __init__(self, r: Sequence, 
                 m: Sequence = [0,0,0], s: float = 0,
                 g_tensor: Sequence = [[-2,0,0],[0,-2,0],[0,0,-2]], aniso_mat = None, occupation = 1,
                 label: str='atom', element_symbol: str='',
                 color: Sequence=[], radius: float=0, 
                 atom_mesh: str='sphere', moment_mesh: str='arrow'):
        '''Create atom instance.

        Parameters
        ----------
        r: (3,) array_like
            Position in fractional (uvw) coordinates: numbers, `Fraction`s or text such as
            '1/3' or '0.3333'. Kept exactly as given, see Notes; reduced to [0, 1).
        m: array_like
            Magnetic moment direction of the atom, in cartesian coordinates.
        s: float
            Spin number of the atom, read exactly like a coordinate.

        Raises
        ------
        ValueError
            If a coordinate isn't a finite number or the text of one.
        '''
        # These have setters and validators within
        self.r = r
        self.m = m
        self.s = s
        self.g_tensor = g_tensor


        # Label
        self.label = label
        if element_symbol:
            # TODO ensure is in database
            pass
        else:
            if self.label[:2] in atom_data:
                self.element_symbol = self.label[:2]
            elif self.label[:1] in atom_data:
                self.element_symbol = self.label[:1]

        ### I now think that these properties should sit somewhere else, like in plot_options

        # Color as input, derived from the element symbol, or black
        if len(color):
            self.color = np.array(color)
        elif self.element_symbol:
            self.color = atom_data[self.element_symbol].RGB
        else:
            self.color = color_data['Black'].RGB

        # Atom radius
        if not bool(radius):
            if self.element_symbol:
                self.radius = atom_data[self.element_symbol].radius
            else:
                self.radius = 0.3
        else:
            self.radius = radius

        self.atom_mesh = atom_mesh
        self.moment_mesh = moment_mesh

    ##############################################################################################################
    @property
    def r(self) -> np.ndarray:
        '''Position in fractional (uvw) coordinates, in [0, 1): a (3,) float array.

        The atom holds it exactly; `r_uvw` gives the exact values.'''
        return np.array(self._r, dtype=float)

    @property
    def r_uvw(self) -> tuple:
        '''Position in fractional (uvw) coordinates, in [0, 1), exactly: a tuple of three `Fraction`s.

        It is the position as given (see `Atom`), reduced to [0, 1), or as an exact
        operation moved it.'''
        return self._r
    
    @r.setter
    @ensure_shape(r_new=(3,))
    def r(self, r_new: Sequence):
        self._r = tuple([_to_fraction(x) % 1 for x in r_new])

    @property
    def m(self) -> np.ndarray[float]:
        '''Magnetic moment of the ion in cartesian coordinates.'''
        return self._m
    
    @m.setter
    @ensure_shape(m_new=(3,))
    def m(self, m_new: Sequence):
        self._m = np.array(m_new, dtype=float)

    @property
    def s(self) -> np.ndarray[float]:
        '''Spin number of the ion'''
        return float(self._s)
    
    @s.setter
    def s(self, s_new: Sequence):
        self._s = _to_fraction(s_new)

    @property
    def g_tensor(self) -> np.ndarray[float]:
        '''g-tensor of the ion, such that the Zeeman term is `H_Zeeman = mu_B * S * g_tensor * Hfield`'''
        return self._g_tensor
    
    @g_tensor.setter
    @ensure_shape(g_tensor_new=(3,3))
    def g_tensor(self, g_tensor_new: Sequence):
        self._g_tensor = np.array(g_tensor_new, dtype=float)


    @property
    def is_mag(self) -> bool:
        '''Is the atom magnetic? A spin other than 0, and a moment larger than
        `config.tolerances.moment` (μ_B), read at call time.'''
        return bool(np.linalg.norm(self.m) > config.tolerances.moment) and (self._s != 0)

    ##############################################################################################################
    def __hash__(self) -> int:
        '''Hash based on position only.'''
        return hash(self._r)
    
    def __lt__(self, other) -> bool:
        '''Implement comparison of atoms for sorting.
        Compares only atomic position.'''
        # compare on fractions for better precision
        return tuple(self._r) < tuple(other._r)
    
    def __eq__(self, other) -> bool:
        # Comparing on Fractions, which should be safe
        return self._r == other._r
    
    def __repr__(self) -> str:
        r_str = [format(x, '') if x.denominator<7 else f'{float(x):.4f}'
                  for x in self._r]
        ret = f'Atom(label={self.label}, id={self._sw_id}, r=[{", ".join(r_str)}], m={self.m}, is_mag={self.is_mag})'
        return ret