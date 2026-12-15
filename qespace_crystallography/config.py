'''Global settings of the `qespace_crystallography` package.

Numerical tolerances
--------------------
`tolerances.numeric`
    Relative tolerance deciding whether a deviation is numerical noise,
    e.g. non-hermiticity of a matrix that is Hermitian by construction.
    Deviations below it, relative to the scale of the checked matrix,
    are corrected silently (logged at DEBUG level), deviations above it
    raise `NumericalToleranceError`.
    Default 1e-10: about 6 orders of magnitude above the round-off of the
    LSWT matrices, well below asymmetries resulting from physical errors.
`tolerances.geometric`
    Tolerance for comparing positions and directions given by the user,
    e.g. fractional coordinates `0.3333`. Used for the orientation of a
    mounted crystal: the sine of the angle between its two reflections,
    and the deviation of a given matrix U from a rotation; for the
    scattering plane: |z| relative to |Q|; and for sites given as floats
    in `MSG.get_point_symmetry` and `MSG.get_orbit`: two positions are
    the same if they differ by a whole cell within it, in each fractional
    coordinate. Positions given as fractions are compared exactly. Also
    whether a symmetry fits the lattice of a `Crystal`: each entry of
    W^T G W - G relative to sqrt(G_ii G_jj), for each generator.
    Default 1e-5.
`tolerances.special_position`
    Distance in Å, measured with the metric of the lattice, within which a
    `Crystal` warns that an atom lies near a special position: a site of
    higher symmetry. The atom is never moved there (ADR-0001). Default 1e-3 Å
    (maintainer, 2026-12-15).
`tolerances.min_distance`
    Distance in Å below which a `Crystal` warns that two of its atoms are too
    close, periodic images included. Default 0.5 Å (maintainer, 2026-12-15):
    shorter than any bond in a solid (O-H, the shortest, is about 0.96 Å), far
    longer than the pairs a misread special position makes.
`tolerances.max_denominator`
    The largest denominator q for which a float given as a coordinate is read as
    a fraction p/q: only if it is bit for bit the float of p/q in its own type,
    so the float 1/3 is 1/3, while 0.33333, 0.3333 or 1 - 2/3 are read by their
    shortest decimal. Text, integers and fractions are always read exactly.
    Default 48 (maintainer, 2026-12-15); 0 turns the recognition off. Read
    when the number is read.
`tolerances.moment`
    Size of a magnetic moment in μ_B at or below which it counts as zero, so
    that an atom with it isn't magnetic (`Atom.is_mag`). Default 1e-10 μ_B.
`tolerances.max_group_order`
    The largest number of operations a group may have; generators that give
    more are refused before a table is made. Default 1024: the largest
    crystallographic point group has 48 operations, times the translations of
    a supercell.

Functions read the tolerances at call time, so changes apply immediately::

    import qespace_crystallography.config as config

    config.tolerances.numeric = 1e-8        # global change

    with config.override_tolerances(numeric=1e-6):
        ...                                 # temporary change
'''
from contextlib import contextmanager
from dataclasses import dataclass, fields, replace


@dataclass
class Tolerances:
    numeric: float = 1e-10
    geometric: float = 1e-5
    special_position: float = 1e-3      # Å
    min_distance: float = 0.5           # Å
    max_denominator: int = 48
    moment: float = 1e-10               # μ_B
    max_group_order: int = 1024


tolerances = Tolerances()


@contextmanager
def override_tolerances(**changes: float):
    '''Temporarily change selected fields of the global `tolerances`.'''
    names = {f.name for f in fields(Tolerances)}
    unknown = set(changes) - names
    if unknown:
        raise TypeError(f'Unknown tolerances {sorted(unknown)}, available: {sorted(names)}')

    previous = replace(tolerances)
    for name, value in changes.items():
        setattr(tolerances, name, value)
    try:
        yield tolerances
    finally:
        for name in names:
            setattr(tolerances, name, getattr(previous, name))


class NumericalToleranceError(ValueError):
    '''A numerical check failed by more than the tolerance.

    Attributes
    ----------
    deviation: float
        Largest relative deviation found.
    tolerance: float
        Tolerance it was compared to.
    indices: list[tuple]
        Batch indices of the failing matrices, empty for unbatched input.
    '''
    def __init__(self, message: str, deviation: float, tolerance: float, indices: list=()):
        super().__init__(message)
        self.deviation = deviation
        self.tolerance = tolerance
        self.indices = list(indices)
