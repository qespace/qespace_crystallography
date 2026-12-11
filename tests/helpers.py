'''Helpers shared across the test suite: reference systems and numpy 1/2 compatibility checks.'''
import re

import numpy as np

from qespace_crystallography import Crystal, MSG, Atom


### numpy 2 prints scalars as `np.float64(1.0)`, numpy 1 as `1.0`
NUMPY_SCALAR_REPR = re.compile(r'np\.(float|int|uint|complex|bool|str|bytes|void|object)\w*\(')

def assert_no_numpy_scalar_repr(text: str):
    '''Strings built from numpy scalars must look the same under numpy 1 and 2'''
    match = NUMPY_SCALAR_REPR.search(text)
    assert match is None, f'numpy scalar repr {match.group(0)!r} in {text!r}'
