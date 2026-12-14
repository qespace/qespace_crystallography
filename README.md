# qespace_crystallography

Python implementation of fundamental concepts in crystallography, designed
as the foundation for other qespace projects.

Its main functionality is to define `Crystal` = `Lattice` + space group + `Atom`s
and investigate their properties, while taking symmetry constraints seriously.
It implements symmetry operations, space groups and magnetic space groups,
atoms and lattices. Only `numpy` is required.

## Installation

With [uv](https://docs.astral.sh/uv/) in your project:

```bash
uv add "qespace_crystallography @ git+https://github.com/qespace/qespace_crystallography"
```

## Quick start

```python
from qespace_crystallography import Crystal, MSG, Atom

# Magnetic space group from its generators
P4mm = MSG.from_xyz_strings(generators=['-y, x, z, +1', 'y, x, z, +1'])

# Atom at fractional (uvw) coordinates, symmetry-equivalent atoms are generated
crystal = Crystal(lattice_parameters=(4, 4, 10, 90, 90, 90),   # a, b, c in Å; angles in degrees
                  MSG=P4mm, atoms=[Atom(label='Cu', r=(0.1, 0.1, 0))])
crystal.A                                                       # direct basis, 3x3
```

A lattice alone, and mounted on an instrument. Both are fixed once made, `replace` gives a changed copy:

```python
from qespace_crystallography.lattice import Lattice, LatticeOriented

lattice = Lattice((4, 5, 7, 85, 100, 115))                      # Å, degrees
warmer = lattice.replace(a=4.02)
m_xyz = lattice.abc2xyz((1, 1, 0))                              # a published moment, crystal frame
lattice.get_tth((1, 0, 0), wavelength=1.5)                      # 2θ in degrees, wavelength in Å

# (1, 1, 0) along +x of the sample frame, (-1, 2, 1) in its xy plane with y > 0
mounted = LatticeOriented((4, 5, 7, 85, 100, 115), orientation=((1, 1, 0), (-1, 2, 1)))
mounted.hkl2xyz((1, 0, 0))                                      # crystal frame, 1/Å, with the 2π
mounted.hkl2sample((1, 0, 0))                                   # sample frame, UB (h, k, l)
mounted.is_in_scattering_plane((1, 0, 0))                       # False
turned = mounted.replace(orientation=((0, 0, 1), (1, 1, 0)))
```

## Compatibility

Declared in `pyproject.toml`: Python `>=3.9`, numpy `>=1.23.3`.
OPEN: which Python and numpy versions are tested after the split from spinwaves.

## Development

```bash
uv sync          # dev environment
uv run pytest    # tests
```

- [DEV.md](DEV.md): commands, dependencies, versioning and releases
- [ARCHITECTURE.md](ARCHITECTURE.md): module map, numerical tolerances, test layout
- [decisions/](decisions/): physics conventions and design decisions
- [CLAUDE.md](CLAUDE.md): rules for AI coding agents working on the project
- [PLAN.md](PLAN.md): current work

## Citation

If you use `qespace_crystallography`, please cite it as described in [CITATION.cff](CITATION.cff).

## Acknowledgements

The code was split out of the `spinwaves` project, which builds on
[SpinW](https://spinw.org) and the formalism of S. Toth and B. Lake,
J. Phys.: Condens. Matter **27**, 166002 (2015)
[DOI: 10.1088/0953-8984/27/16/166002](https://doi.org/10.1088/0953-8984/27/16/166002).

Development is assisted by [Claude Code](https://claude.com/claude-code) (Anthropic).
The maintainer reviews every change before it reaches `main`.
