'''Operations {W|w} with time reversal theta: exact arithmetic and the text form.

The common part of `cSymOp` and `mSymOp` (CONV-0006): W is an integer matrix with
det W = +-1, w a translation of rationals reduced to [0, 1), theta = +-1. Both are
in fractional coordinates of one cell. Operations compose from right to left,
{W1|w1}{W2|w2} = {W1 W2 | W1 w2 + w1}, theta = theta1 theta2.
'''
import numbers
import re
from fractions import Fraction
from math import gcd

import numpy as np

from .group import SymOp

_TOKEN = re.compile(r'\s*(?:(\d+)|([A-Za-z])|(\S))')


def _det(W) -> int:
    '''Determinant of an integer 3x3 matrix, exactly.'''
    return (W[0][0] * (W[1][1] * W[2][2] - W[1][2] * W[2][1])
            - W[0][1] * (W[1][0] * W[2][2] - W[1][2] * W[2][0])
            + W[0][2] * (W[1][0] * W[2][1] - W[1][1] * W[2][0]))


def _inverse(W, det: int) -> tuple:
    '''Inverse of an integer 3x3 matrix with det = +-1: its adjugate times det, exactly.'''
    cofactor = lambda i, j: (W[(j + 1) % 3][(i + 1) % 3] * W[(j + 2) % 3][(i + 2) % 3]
                             - W[(j + 1) % 3][(i + 2) % 3] * W[(j + 2) % 3][(i + 1) % 3])
    return tuple(tuple(det * cofactor(i, j) for j in range(3)) for i in range(3))


def _read_coordinate(field: str, text: str) -> tuple[list, Fraction]:
    '''One coordinate field, such as `-x+y+1/2`: a row of W and a component of w.

    Terms in any order, each with a sign except the first: a letter x, y or z with an
    optional integer factor (`2y`, `2*y`), or a fraction p/q or an integer. Terms are
    summed, so `x+1/2+1/2` is `x+1`.
    '''
    def refuse(reason):
        raise ValueError(f'{text!r}: {reason}, in the field {field.strip()!r}')

    def unexpected(kind, value):
        if value == '.':
            refuse('a decimal point; translations are written as fractions, such as 1/2')
        refuse(f'text left over, {value!r}' if kind != 'other' else f'an unexpected {value!r}')

    tokens = []
    for number, letter, other in _TOKEN.findall(field):
        tokens.append(('number', int(number)) if number else ('letter', letter) if letter else ('other', other))
    if not tokens:
        refuse('an empty field')

    row, translation, i = [0, 0, 0], Fraction(0), 0
    while i < len(tokens):
        sign = 1
        kind, value = tokens[i]
        if kind == 'other' and value in '+-':
            sign, i = (1 if value == '+' else -1), i + 1
        elif i > 0:
            unexpected(kind, value)
        if i == len(tokens):
            refuse('a sign without a term')

        kind, value = tokens[i]
        number = None
        if kind == 'number':
            number, i = Fraction(value), i + 1
            if i < len(tokens) and tokens[i] == ('other', '/'):
                if i + 1 == len(tokens) or tokens[i + 1][0] != 'number':
                    refuse('a fraction without a denominator')
                if tokens[i + 1][1] == 0:
                    refuse('a denominator 0')
                number, i = number / tokens[i + 1][1], i + 2
            if i < len(tokens) and tokens[i] == ('other', '*'):
                i += 1
                if i == len(tokens) or tokens[i][0] != 'letter':
                    refuse('a factor without x, y or z')
        if i < len(tokens) and tokens[i][0] == 'letter':
            letter = tokens[i][1]
            if letter not in 'xyz':
                refuse(f'the letter {letter!r}; coordinates are x, y and z')
            factor = 1 if number is None else number
            if factor.denominator != 1:
                refuse(f'the factor {factor} of {letter}; W has integer entries')
            row['xyz'.index(letter)] += sign * int(factor)
            i += 1
        elif number is not None:
            translation += sign * number
        else:
            unexpected(kind, value)
    return row, translation


def read_operation(text: str, magnetic: bool) -> tuple:
    '''(W, w, theta) of an operation in its text form; theta is 1 if `magnetic` is False.

    Three coordinate fields, such as `-y+1/2, x, z+3/4`, and for a magnetic operation the
    time reversal as a fourth field, `+1` or `-1`. Refuses anything else with a
    `ValueError` that names the string.
    '''
    if not isinstance(text, str):
        raise TypeError(f'An operation is read from a string, got {text!r}')
    fields = text.split(',')
    if magnetic and len(fields) == 3:
        raise ValueError(f'{text!r}: three fields; a magnetic operation has the time reversal, +1 or -1, '
                         'as a fourth field, such as "x, y, z, +1"')
    if not magnetic and len(fields) == 4:
        raise ValueError(f'{text!r}: four fields; an operation without time reversal has three, such as "x, y, z"')
    if len(fields) != (4 if magnetic else 3):
        raise ValueError(f'{text!r}: {len(fields)} fields; expected {4 if magnetic else 3}, such as '
                         f'"{"x, y, z, +1" if magnetic else "x, y, z"}"')

    theta = 1
    if magnetic:
        theta_text = fields.pop().replace(' ', '')
        if theta_text not in ('+1', '-1', '1'):
            raise ValueError(f'{text!r}: the time reversal {theta_text!r} is not +1 or -1')
        theta = -1 if theta_text == '-1' else 1

    W, w = [], []
    for field in fields:
        row, translation = _read_coordinate(field, text)
        W.append(row)
        w.append(translation)
    return W, w, theta


def _format_translation(t: Fraction) -> str:
    return f'+{t}' if t else ''


class SeitzOperation(SymOp):
    '''A symmetry operation ({W|w}, theta) (CONV-0006), fixed once made.

    Parameters
    ----------
    matrix: (3, 3) array_like of int
        W, in fractional coordinates; integer entries and det W = +-1.
    translation: (3,) array_like of int or Fraction
        w, in fractional coordinates, exact; reduced to [0, 1), since operations that
        differ by a whole cell are the same.
    time_reversal: int
        theta, +1 or -1.

    Raises
    ------
    ValueError
        W isn't an integer matrix with det +-1, theta isn't +-1, or the operation is a
        translation by a whole cell with time reversal (see below).
    TypeError
        A component of w isn't exact (a float).

    Notes
    -----
    A translation by a whole cell with theta = -1, such as (1, 0, 0), is refused: in the
    cell of CONV-0006 it would be time reversal itself, which forbids every moment. It
    comes from a group given in another cell, as the parent cell or the OG description;
    bring the group to the magnetic cell first. Time reversal itself, `x, y, z, -1`,
    stays valid.
    '''
    _magnetic: bool = True

    def __init__(self, matrix, translation, time_reversal: int):
        W = np.asarray(matrix)
        if W.shape != (3, 3):
            raise ValueError(f'W must be a 3x3 matrix, got the shape {W.shape}')
        if not np.all(np.mod(W, 1) == 0):
            raise ValueError(f'W must have integer entries, got {W.tolist()}')
        W = tuple(tuple(int(x) for x in row) for row in W)
        det = _det(W)
        if det not in (1, -1):
            raise ValueError(f'W must have the determinant +1 or -1, got {det} for {[list(row) for row in W]}')

        if len(translation) != 3:
            raise ValueError(f'w must have 3 components, got {len(translation)}')
        w = []
        for x in translation:
            if not isinstance(x, numbers.Rational):
                raise TypeError(f'w must be exact, int or Fraction, got {x!r} in {list(translation)!r}')
            w.append(Fraction(int(x)) if isinstance(x, numbers.Integral) else Fraction(x.numerator, x.denominator))

        if time_reversal not in (1, -1):
            raise ValueError(f'The time reversal must be +1 or -1, got {time_reversal!r}')
        theta = int(time_reversal)

        if (theta == -1 and W == ((1, 0, 0), (0, 1, 0), (0, 0, 1))
                and all(x.denominator == 1 for x in w) and any(w)):
            raise ValueError(f'A translation by a whole cell with time reversal, {[str(x) for x in w]}: in the cell '
                             'of the operations it would be time reversal itself, which forbids every moment. '
                             'Bring the group to a cell that keeps the moments first (CONV-0006).')
        self._set(W, tuple(x % 1 for x in w), theta)

    def _set(self, W: tuple, w: tuple, theta: int):
        self._W, self._w, self._theta = W, w, theta
        self._hash = hash((W, w, theta))

    @classmethod
    def _from_parts(cls, W: tuple, w: tuple, theta: int):
        '''An operation from parts that are valid already, w not yet reduced.'''
        g = object.__new__(cls)
        g._set(W, tuple(x % 1 for x in w), theta)
        return g

    @classmethod
    def from_string(cls, symop_str: str):
        '''Read an operation from its text form; see the class for the fields.

        Raises a `ValueError` that names the string when it can't be read whole.
        '''
        W, w, theta = read_operation(symop_str, magnetic=cls._magnetic)
        try:
            return cls._make(W, w, theta)
        except ValueError as error:
            raise ValueError(f'{symop_str!r}: {error}') from None

    @classmethod
    def _make(cls, W, w, theta):
        return cls(np.array(W), w, theta)

    @classmethod
    def identity(cls):
        '''The identity, `x, y, z` without time reversal.'''
        return cls._from_parts(((1, 0, 0), (0, 1, 0), (0, 0, 1)), (Fraction(0),) * 3, 1)

    ##############################################################################
    # Properties: copies that can't be changed

    @property
    def matrix(self) -> np.ndarray:
        '''W, the rotation part in fractional coordinates; a read-only (3, 3) int64 array.'''
        W = np.array(self._W, dtype=np.int64)
        W.flags.writeable = False
        return W

    @property
    def translation(self) -> np.ndarray:
        '''w, the translation in fractional coordinates, in [0, 1); a read-only (3,) float array.'''
        w = np.array([float(x) for x in self._w])
        w.flags.writeable = False
        return w

    @property
    def inversion(self) -> int:
        '''det W, +1 for a proper and -1 for an improper rotation.'''
        return _det(self._W)

    @property
    def character(self) -> int:
        '''Trace of W.'''
        return self._W[0][0] + self._W[1][1] + self._W[2][2]

    @property
    def order(self) -> int:
        '''The order of the operation: the smallest N > 0 with g^N = 1.

        A whole cell counts as no translation (CONV-0006), and time reversal is counted:
        a 2-fold axis, a 2_1 screw axis and `x, y, z, -1` have the order 2, a 3-fold axis
        with time reversal 6.
        '''
        I = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
        power, n = self, 1
        while power._W != I:
            if n == 6:
                raise ValueError(f'{self.to_string()!r}: W has no finite order of 1, 2, 3, 4 or 6')
            power, n = power * self, n + 1
        # power = {I|t}, theta': a pure translation of the order lcm of the denominators of t
        m = 1
        for t in power._w:
            m = m * t.denominator // gcd(m, t.denominator)
        if power._theta ** m == -1:
            m *= 2
        return n * m

    ##############################################################################
    # Group operations, exact

    def __mul__(self, other):
        '''{W1|w1}{W2|w2} = {W1 W2 | W1 w2 + w1}, theta1 theta2: `other` acts first.'''
        if type(other) is not type(self):
            raise TypeError(f'Multiplication supported only for {self.__class__.__name__!r} types')
        A, B = self._W, other._W
        W = tuple(tuple(A[i][0] * B[0][j] + A[i][1] * B[1][j] + A[i][2] * B[2][j] for j in range(3)) for i in range(3))
        w = tuple(A[i][0] * other._w[0] + A[i][1] * other._w[1] + A[i][2] * other._w[2] + self._w[i] for i in range(3))
        return self._from_parts(W, w, self._theta * other._theta)

    def inv(self):
        '''{W|w}^-1 = {W^-1 | -W^-1 w}, with the same theta; exact.'''
        W = _inverse(self._W, _det(self._W))
        w = tuple(-(W[i][0] * self._w[0] + W[i][1] * self._w[1] + W[i][2] * self._w[2]) for i in range(3))
        return self._from_parts(W, w, self._theta)

    @staticmethod
    def check_finite(generators) -> None:
        '''Refuse generators whose matrices W can't belong to a finite group.

        The W of a crystallographic group form a finite group of integer matrices: at most
        48 of them, each of order 1, 2, 3, 4 or 6. Checked on W alone, before any table of
        the group is made; translations are bounded by the order of the group (`Group`).

        Raises
        ------
        ValueError
            Naming the generator or the number of W found.
        '''
        I = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
        product = lambda A, B: tuple(tuple(sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)) for i in range(3))
        for g in generators:
            power, order = g._W, 1
            while power != I and order <= 6:
                power, order = product(power, g._W), order + 1
            if order not in (1, 2, 3, 4, 6):
                raise ValueError(f'{g.to_string()!r}: W has no finite order of 1, 2, 3, 4 or 6, '
                                 'so it generates an infinite group')
        found = {I}
        frontier = [I]
        while frontier:
            new = []
            for A in frontier:
                for g in generators:
                    B = product(A, g._W)
                    if B not in found:
                        found.add(B)
                        new.append(B)
            if len(found) > 48:
                raise ValueError(f'The matrices W of {[g.to_string() for g in generators]} make more than 48 '
                                 'different W, so they generate an infinite group')
            frontier = new

    def __eq__(self, other) -> bool:
        if type(other) is not type(self):
            return NotImplemented
        return (self._W, self._w, self._theta) == (other._W, other._w, other._theta)

    def __hash__(self) -> int:
        return self._hash

    ##############################################################################
    # Text

    def to_string(self) -> str:
        '''The text form: each coordinate field as `-x+y+1/2`, with the translation in
        [0, 1) last; for a magnetic operation the time reversal `+1` or `-1` as a fourth field.'''
        fields = []
        for row, t in zip(self._W, self._w):
            field = ''
            for factor, letter in zip(row, 'xyz'):
                if factor:
                    field += ('+' if factor > 0 else '-') + (str(abs(factor)) if abs(factor) != 1 else '') + letter
            field = (field + _format_translation(t)) or '0'
            fields.append(field[1:] if field[0] == '+' else field)
        if self._magnetic:
            fields.append(f'{self._theta:+d}')
        return ', '.join(fields)

    def __repr__(self) -> str:
        return f'<{self.__class__.__name__} {self.to_string()!r}>'
