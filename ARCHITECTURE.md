# qespace_crystallography — Developer Guide

## What this library does

`qespace_crystallography` describes crystals: lattices and their frames, symmetry operations,
space groups and magnetic space groups, atoms, and crystals built from them. It is the bottom
layer of the qespace suite and depends on `numpy` only.

## Module map

```
qespace_crystallography/
├── atom.py                  # Atom: position, moment, spin, g-tensor
├── lattice.py               # Lattice, LatticeOriented: coordinate transforms, fixed once made
├── crystal.py               # Crystal(Lattice): atoms + MSG, generates full unit cell
├── config.py                # Global tolerances, override_tolerances(), NumericalToleranceError
├── symmetry/
│   ├── group.py             # SymOp (ABC), Group[T] (generic, Cayley BFS)
│   ├── _seitz.py            # SeitzOperation(SymOp): exact {W|w} with theta, and the reader of its text form
│   ├── magnetic_symmetry.py # mSymOp(SeitzOperation), MSG(Group[mSymOp])
│   └── crystall_space_group.py  # cSymOp(SeitzOperation), SG(Group[cSymOp])
├── databases/               # database.py (DataBase interface), implement_txt.py (tables from data_tables/)
├── utils/
│   ├── linalg.py            # Tolerance-checked hermitian_eig/regularized_cholesky, rotations, DMI, vector ops
│   ├── arrays.py            # Structured dtypes, shape-validation decorators
│   ├── functions.py         # Peak shapes
│   ├── physics.py           # Bose-Einstein occupation
│   ├── symmetry.py          # transform_atom
│   └── graphics.py          # Checks for optional graphics dependencies
└── data_tables/             # Raw database text files
```

`utils/functions.py`, `utils/physics.py` and the LSWT-oriented parts of `utils/linalg.py`
are outside the scope of the package (CLAUDE.md 3.4) and still to be removed;
so are the ion, form-factor, isotope and colour tables.

## Core class hierarchy

```
SymOp (ABC)  ←── group.py
└── SeitzOperation  ←── _seitz.py         (matrix + translation + time_reversal, exact)
    ├── cSymOp   ←── crystall_space_group.py  (time_reversal always +1, three fields)
    └── mSymOp   ←── magnetic_symmetry.py     (four fields)

Group[T: SymOp]  ←── group.py  (generic, Cayley-BFS)
├── SG   = Group[cSymOp]
└── MSG  = Group[mSymOp]

Lattice  ←── lattice.py
├── LatticeOriented(Lattice)  ←── lattice.py  (orientation U of a mounted crystal)
└── Crystal(Lattice)  ←── crystal.py  (atoms + MSG)
```

A lattice is fixed once it is made (ADR-0003): no setters, matrices are handed out as read-only
copies, and `replace` gives a changed copy. `Crystal.replace` raises `TypeError`.

The conversions name both bases (ADR-0002): `uvw2xyz`, `hkl2xyz` and their inverses use the crystal
frame, also for a mounted crystal; `LatticeOriented` adds `uvw2sample`, `hkl2sample` and their inverses
for the sample frame. `abc2xyz` only reads published moments.

## Conventions and design decisions

The physics conventions are CONVs in `decisions/conventions/`, the design decisions ADRs in
`decisions/adr/`. The CONVs and ADR-0003 are accepted, ADR-0001 and ADR-0002 are drafts.

| Record | Content |
|---|---|
| CONV-0001 | Vectors as columns, matrices of vectors, rotations |
| CONV-0002 | Units: Å, degree, μ_B |
| CONV-0003 | 2π in the reciprocal basis |
| CONV-0004 | Cartesian frame of the crystal: a along x, c* along z |
| CONV-0005 | Orientation of a mounted crystal, U and UB |
| CONV-0006 | Symmetry operations, time reversal, magnetic moments |
| ADR-0001 | Exact arithmetic for symmetry |
| ADR-0002 | The basis of a vector is explicit in its name |
| ADR-0003 | A lattice is fixed once it is made |


Design of the code that no ADR records yet:

- Atoms are ordered with the magnetic ones first; not so for symmetry-generated atoms (`AUDIT.md` A1).
- Operations are hashed on their exact components: W as Python integers, w as `Fraction`s in [0, 1), θ.
- An atom holds its position as three `Fraction`s in [0, 1), read as given (ADR-0001): integers,
  fractions and text exactly; a float that is bit for bit the float of p/q in its own type, with
  q ≤ `config.tolerances.max_denominator` (48, read when the number is read; 0 turns it off), as p/q; any
  other float by its shortest decimal (`repr`, or for a numpy float the shortest decimal of its own type). `Atom.r_uvw` returns them, `Atom.r` the
  same as floats. Atoms are equal and hashed by their exact position.
- An exact position moves exactly: `mSymOp.transform_position` gives a tuple of `Fraction`s for a position
  of integers or `Fraction`s, a float array otherwise, and `Crystal` moves `r_uvw`. `MSG.get_orbit` and
  `get_point_symmetry` compare exact positions exactly; `get_orbit` returns its positions as floats.

## Numerical tolerances (`config.py`)

One rule for deviations that should be numerical noise: compare **relative** to the scale of the
checked object against `config.tolerances.numeric` (default `1e-10`); below it correct silently
(logged at DEBUG on logger `Numerics`), above it raise `NumericalToleranceError` (a `ValueError`
carrying `deviation`, `tolerance` and failing batch `indices`). Read the tolerance at call time,
never as a default argument, so `config.tolerances.numeric = ...` and `override_tolerances(...)` apply.
`config.tolerances.geometric` (`1e-5`) is for comparing user-given positions and directions, such as
the two reflections of an orientation, the distance from the scattering plane, or two sites given as
floats in `MSG.get_point_symmetry` and `MSG.get_orbit` (modulo a whole cell, per fractional coordinate;
sites given as fractions are compared exactly), and whether the symmetry of a `Crystal` fits its lattice
(each entry of WᵀGW − G relative to √(G_ii G_jj), for each generator, CONV-0006), for an atom looked up
by a float position in `Crystal.get_magatom_id`, and for the check that equivalent atoms carry the moments
the group asks for (`Group.symmetrize`, each component relative to the largest).
`config.tolerances.moment` (10⁻¹⁰ μ_B) is the size of a moment that counts as zero (`Atom.is_mag`), and
`config.tolerances.max_group_order` (1024) the largest group (`Group.check_order`). No precision or limit
is kept anywhere else.
`config.tolerances.special_position` (10⁻³ Å) and `config.tolerances.min_distance` (0.5 Å) are distances
in Å, read when a `Crystal` is made: it warns once about the atoms given within the first of a special
position, and once about the pairs of atoms closer than the second, periodic images included. Both
measure with the metric of the lattice; neither moves an atom.

A special position is found in exact arithmetic (`crystal.py`): each operation with W ≠ 1 fixes the points
(W − I) p = n − w, with n the whole cell nearest to g(r) − r; those within `special_position` of r are
intersected, nearest first, and the point of the intersection nearest to r in the metric is named with the
distance. Coordinates the intersection fixes stay exact; the free ones are floats.

## Group theory layer (`symmetry/group.py`)

`Group[T]` is generic and works with any `SymOp` subclass.
Before any table is made, the generators are checked: for operations {W|w} the W must form a finite
group (at most 48, each of order 1, 2, 3, 4 or 6; `SeitzOperation.check_finite`), and the group may have
at most `config.tolerances.max_group_order` (1024) operations (`Group.check_order`), so an infinite or very large group is
refused within milliseconds. W may have any integer entries and w any denominator (ADR-0001).

Construction uses **Cayley-graph BFS**: generates all elements, full multiplication table,
and labeled adjacency graph in one pass. Key data structures built at init:

- `_operations`: ordered list of all group elements
- `_mult_table`: `dict[(a,b)] → a*b`
- `_adjacency`: Cayley graph edges
- `_adjacency_tensor`: per-generator `n×n` adjacency matrices
- `_index_of`: `dict[g] → int`

`Group.symmetrize(obj, transform_func, check_attrs=[])` applies all operations to `obj`,
deduplicates by hash/equality, and optionally warns if attributes of equivalent objects disagree.

## Operation design notes

- `cSymOp` and `mSymOp` share `SeitzOperation` (private module `_seitz.py`): one reader, one rule for
  reducing w to [0, 1), exact products and inverses (integer adjugate, since det W = ±1).
- An operation is fixed once made: `matrix` and `translation` are read-only copies; W, w and θ are
  checked when it is made from its parts (integer W with det ±1, exact w, θ = ±1, no whole cell
  with time reversal, CONV-0006). Products and inverses skip the checks.
- `from_string` reads the text form without evaluating it as Python: terms in any order, summed;
  it refuses anything else with a `ValueError` that names the string. A group is made with `from_strings`.
- `identity()` is a `@classmethod` — subclass-safe
- `__mul__` and `inv()` use `self.__class__(...)` — subclass-safe
- `__hash__` and `__eq__` are based on the same exact components
- `translation` property returns a `float` array; the operation holds w as `Fraction`s

## Test structure

`tests/` mirrors the package: `qespace_crystallography/<pkg>/<module>.py` is tested in
`tests/<pkg>/test_<module>.py`; a package `__init__.py` with its own logic is tested in
`tests/<pkg>/test_init.py`. Modules without tests yet have a stub file: a docstring listing the
objects to cover, no test functions.

```
tests/
├── __init__.py, conftest.py   # conftest.py: fixtures (none at the moment)
├── markers.py                 # Skip markers for optional dependencies: needs_matplotlib, needs_vispy, needs_scipy, ...
├── helpers.py                 # `assert_no_numpy_scalar_repr`
├── test_init.py               # __init__.py: core import loads no graphics libraries
├── test_atom.py, test_config.py, test_crystal.py, test_lattice.py
├── databases/                 # test_database.py, test_implement_txt.py
├── symmetry/
│   ├── __init__.py            # `make_perm_symop(n)` factory and generator fixtures
│   ├── _references.py         # NiO and GdMn2O5: operations of Perez-Mato et al. (2015), NiO by brute force
│   ├── test_group.py          # Group axioms, Cayley graph, symmetrize
│   ├── test_magnetic_symmetry.py
│   └── test_crystall_space_group.py
├── utils/                     # test_init.py, test_arrays.py, test_functions.py, test_graphics.py,
│                              # test_linalg.py, test_physics.py, test_symmetry.py
└── data/                      # Input data for tests, not tests themselves (msg_223p105.py)
```

`__init__.py` files in `tests/` are present at the moment; CLAUDE.md 7.1 asks for none (OPEN).

**numpy 1/2 compatibility.** Test files of `atom`, `crystal`, `magnetic_symmetry` and
`crystall_space_group` have a section `numpy 1/2 compatibility` guarding behaviour numpy 2 changed:
default integer on Windows (int32 to int64), scalar reprs (`np.int64(1)`), NEP 50 promotion
(`float32` kept), sorting of object arrays in `np.unique`. Known breaks are strict xfails,
conditioned on the numpy/Python version where the behaviour differs.

`make_perm_symop(n)` (in `tests/symmetry/__init__.py`) generates a `SymOp` class
for permutations on `n` points — used as lightweight stubs for group tests.

## Active refactoring notes

- `Group` was made generic (`Group[T]`) — ongoing work to consolidate `MSG` as `Group[mSymOp]`
- `mSymOp` now correctly inherits from `SymOp` ABC
- `MSG` in `magnetic_symmetry.py` still has its own group-generation algorithm (older, slower pairwise closure) and duplicates some `Group` logic — planned to be replaced by `Group[mSymOp]`

## Supported versions

Package managed with `uv`. Core dependency is `numpy` only.

| | Declared in `pyproject.toml` |
|---|---|
| Python | `>=3.9` |
| numpy | `>=1.23.3` |

numpy 1.23.0-1.23.2 cannot evaluate the `np.ndarray[float]` annotations used across the code base.
OPEN: which Python and numpy versions are tested after the split.
