"""Lattice implementation.
Main functionality is transformation between coordinate systems
of direct and reciprocal lattices, as well as their cartesian bases.

Units are angstrom, 1/angstrom and degrees (CONV-0002). The reciprocal basis
carries the 2pi (CONV-0003).

Lattice
---------------------
Holder and validator of lattice parameters with functionalities
of coordinate system transformations.

LatticeOriented
-------------------
`Lattice` equipped with orientation. Adds the coordinate transformations
to the sample frame; `xyz` stays the crystal frame.
"""
import numpy as np

from . import config
from .utils.arrays import ensure_shape

from typing import Sequence, Union

import logging
logger = logging.getLogger('Lattice')

_PARAMETER_NAMES = ('a', 'b', 'c', 'alpha', 'beta', 'gamma')


def _check_parameters(lattice_pars: Sequence[float]) -> tuple[float, ...]:
    '''Lattice parameters `(a, b, c, alpha, beta, gamma)` in angstrom and degrees, as floats.

    Raises `ValueError` if they don't make a cell.
    '''
    values = np.asarray(lattice_pars, dtype=float)
    if values.shape != (6,):
        raise ValueError('Expected six lattice parameters (a, b, c, alpha, beta, gamma), '
                         f'got the shape {values.shape}')
    parameters = tuple(values.tolist())

    for name, value in zip(_PARAMETER_NAMES[:3], parameters[:3]):
        if not 0 < value < np.inf:
            raise ValueError(f'Lattice length {name} must be finite and larger than 0 angstrom, got {value}')
    for name, value in zip(_PARAMETER_NAMES[3:], parameters[3:]):
        if not 0 < value < 180:
            raise ValueError(f'Lattice angle {name} must be finite, between 0 and 180 degrees, got {value}')

    # (V/abc)^2 as a product, which is zero or negative when a, b, c can't close a cell
    angles = np.radians(parameters[3:])
    half_sum = np.sum(angles)/2
    if 4*np.sin(half_sum)*np.prod(np.sin(half_sum - angles)) <= config.tolerances.numeric:
        alpha, beta, gamma = parameters[3:]
        raise ValueError(f'Lattice angles {alpha=}, {beta=}, {gamma=} do not make a cell: each must be smaller '
                         'than the sum of the other two, and all three together smaller than 360 degrees')
    return parameters


def _read_only(matrix: np.ndarray) -> np.ndarray:
    '''Read-only copy: whatever is done to it, the lattice stays as it is.'''
    matrix = matrix.copy()
    matrix.setflags(write=False)
    return matrix


class Lattice(object):
    """Class to describe a generic lattice system defined by six lattice
    parameters, (three constants and three angles).

    A lattice is fixed once it is made: no parameter can be set and the matrices
    are read-only. `replace` gives a copy with some parameters changed.

    Raises `ValueError` if the parameters are not finite, or don't make a cell.

    Parameters
    ----------
    lattice_pars : sequence of 6 floats
        `(a, b, c, alpha, beta, gamma)`: lengths in angstrom, angles in degrees.
        alpha is the angle between b and c, beta between a and c, gamma between a and b.

    Attributes
    ----------
    a, b, c
    alpha, beta, gamma
    lattice_parameters
    lengths
    angles
    A
    B
    G
    Gstar
    volume
    reciprocal_volume

    Conventions
    -----------
    1. The crystal frame `xyz` is one right-handed Cartesian frame for direct and reciprocal
       space (CONV-0004):
        - a along +x,
        - b in the xy plane, with y > 0,
        - c with z > 0, so c* along +z.
       Neither b nor b* is along y, unless the angles of the cell make it so.
    2. Vectors are columns, and matrices hold basis vectors as columns (CONV-0001):
        - r_xyz = A (u,v,w), in angstrom; A is upper triangular,
        - Q_xyz = B (h,k,l), in 1/angstrom; B is lower triangular.
    3. B carries the 2pi, so A.T @ B = 2pi eye(3) and |Q| = 2pi/d (CONV-0003).
       (h,k,l) never carry it.
    4. The phase is Q_xyz . r_xyz = 2pi (hu + kv + lw).
    5. Methods take arrays of any shape, with the three components on the last axis.
    """

    def __init__(self, lattice_pars: Sequence[float]):
        self._lattice_parameters = _check_parameters(lattice_pars)

        # A matrix follows convention 1 (CONV-0004)
        self._A = self._constructA(*self._lattice_parameters)

        # B matrix based on the perpendicularity condition to A
        # with the 2pi factor
        # To get column representation it needs to be transposed
        self._B = 2*np.pi* np.linalg.inv(self._A).T

        # Metric tensor of real space
        self._G = self._A.T @ self._A

        # Metric tensor of reciprocal space
        self._Gstar = self._B.T @ self._B

    def replace(self, **changes: float) -> 'Lattice':
        '''Copy of the lattice with some of the parameters changed, checked like a new one.

        Parameters
        ----------
        a, b, c : float, optional
            New lengths in angstrom.
        alpha, beta, gamma : float, optional
            New angles in degrees.

        Returns
        -------
        Lattice
            The changed copy. The lattice itself stays as it is.

        Examples
        --------
        >>> warmer = lattice.replace(a=4.02)
        '''
        return self.__class__(self._changed_parameters(changes))

    def _changed_parameters(self, changes: dict) -> list[float]:
        '''The six lattice parameters with `changes` applied, by name.'''
        unknown = set(changes) - set(_PARAMETER_NAMES)
        if unknown:
            raise TypeError(f'{self.__class__.__name__}.replace got unknown names {sorted(unknown)}')
        return [changes.get(name, value) for name, value in zip(_PARAMETER_NAMES, self._lattice_parameters)]

    #################################################################################################
    # Core methods

    @staticmethod
    def _constructA(a: float, b: float, c: float, alpha: float, beta: float, gamma: float) -> np.ndarray:
        '''
        Construct the `A` matrix as crystal axes in orthonormal system, ie a||x, b in xy plane, c accordingly.

        With the convention of the `Lattice` it is an upper triangular matrix with columns representing
        lattice vectors in cartesian coordinates.'''
        
        alpha, beta, gamma = np.radians([alpha, beta, gamma])
        bx = b*np.cos(gamma)
        by = b*np.sin(gamma)
        
        cx = c*np.cos(beta)
        cy = c*(np.cos(alpha)-np.cos(gamma)*np.cos(beta))/np.sin(gamma)
        cz  = np.sqrt(c*c-cx*cx-cy*cy)
        
        return np.array([[a,bx,cx],[0,by,cy],[0,0,cz]])

    def __repr__(self):
        return f"{self.__class__.__name__}(a={self.a}, b={self.b}, c={self.c}, alpha={self.alpha}, beta={self.beta}, gamma={self.gamma}>"
    
    
    #################################################################################################
    # Defining properties
    @property
    def A(self):
        '''Direct basis vectors a, b, c as columns, in the crystal frame, in angstrom.
        Upper triangular: a along +x, b in the xy plane with y > 0, c with z > 0 (CONV-0004).

        Transforms fractional coordinates to Cartesian ones: r_xyz = A (u,v,w).

        Shortcut to define lattice vectors:
        >>> a, b, c = A.T
        '''
        return _read_only(self._A)

    @property
    def B(self):
        '''Reciprocal basis vectors a*, b*, c* as columns, in the crystal frame, in 1/angstrom.
        Lower triangular, with c* along +z (CONV-0004). It carries the 2pi: A.T @ B = 2pi eye(3)
        (CONV-0003).

        Transforms reciprocal lattice coordinates to Cartesian ones: Q_xyz = B (h,k,l).

        Shortcut to define reciprocal lattice vectors:
        >>> astar, bstar, cstar = B.T
        '''
        return _read_only(self._B)

    @property
    def G(self):
        '''Metric tensor of the direct lattice, in angstrom^2.
        G = A.T @ A
        '''
        return _read_only(self._G)


    @property
    def Gstar(self):
        '''Metric tensor of the reciprocal lattice, in 1/angstrom^2.
        Gstar = B.T @ B

        Allows to calculate products of vector in hkl base.
        Note, that due to 2pi factor in B matrix, it contains the 4pi**2 factor.
        '''
        return _read_only(self._Gstar)

    #################################################################################################
    # Properties
    @property
    def lattice_parameters(self) -> tuple[float, ...]:
        '''Lattice parameters `(a,b,c, alpha,beta,gamma)`, in Angstroms and degrees.'''
        return self._lattice_parameters

    @property
    def a(self) -> float:
        """First lattice parameter `a` in Angstrom."""
        return self._lattice_parameters[0]

    @property
    def b(self) -> float:
        """Second lattice parameter `b` in Angstrom."""
        return self._lattice_parameters[1]

    @property
    def c(self) -> float:
        """Third lattice parameter `c` in Angstrom."""
        return self._lattice_parameters[2]
    

    @property
    def alpha(self) -> float:
        """First lattice angle `alpha` in degrees."""
        return self._lattice_parameters[3]

    @property
    def beta(self) -> float:
        """Second lattice angle `beta` in degrees."""
        return self._lattice_parameters[4]

    @property
    def gamma(self) -> float:
        """Third lattice angle `gamma` in degrees."""
        return self._lattice_parameters[5]

    @property
    def lengths(self) -> tuple[float, ...]:
        """Lattice lengths `(a, b, c)` in Angstrom."""
        return self._lattice_parameters[:3]

    @property
    def angles(self) -> tuple[float, ...]:
        """Lattice angles `(alpha, beta, gamma)` in degrees."""
        return self._lattice_parameters[3:]

    @property
    def volume(self) -> float:
        """Volume of the unit cell in [A^3]."""
        return np.sqrt(np.linalg.det(self.G))

    @property
    def reciprocal_volume(self) -> float:
        """Volume of the reciprocal unit cell in [1/A^3], (2pi)^3/volume (CONV-0003)."""
        return np.sqrt(np.linalg.det(self.Gstar))

    #################################################################################################
    # Coordinate transforms
    
    @ensure_shape(uvw=(...,3))
    def uvw2xyz(self, uvw: Sequence[float]) -> np.ndarray[float]:
        '''
        Calculate direct cartesian coordinates [x,y,z] (crystal frame, angstrom) from direct lattice coordinates [u,v,w].
        
        Parameters:
            uvw : array_like
                Crystal coordinates or list of crystal coordinates
                
        Returns: ndarray
            Vector in real space or list of vectors in real space.
        '''       
        return np.einsum('ij,...j', self.A, uvw)
    
    @ensure_shape(xyz=(...,3))
    def xyz2uvw(self, xyz: Sequence[float]) -> np.ndarray[float]:
        '''
        Calculate the direct lattice coordinates [u,v,w] based on the direct cartesian coordinates [x,y,z] (crystal frame, angstrom).
        
        Parameters:
            xyz: array_like
                Direct space coordinates or list of thereof.
                
        Returns: ndarray
            Crystal coordinates.
        '''       
        return np.einsum('ij,...j', np.linalg.inv(self.A), xyz)

    @ensure_shape(hkl=(...,3))
    def hkl2xyz(self, hkl: Sequence[float]) -> np.ndarray[float]:
        '''
        Calculate reciprocal cartesian coordinates (kx,ky,kz) (crystal frame, 1/angstrom, with the 2pi) based on the reciprocal lattice coordinates (h,k,l).
                     
        Parameters
        ----------
        hkl : array_like, (...,3)
            Reciprocal lattice coordinates.
                
        Returns
        ------- 
        Qxyz: ndarray, (...,3)
            Vector in reciprocal space or list of vectors in reciprocal space.
        '''        
        return  np.einsum('ij,...j', self.B, hkl)
        
    @ensure_shape(xyz=(...,3))
    def xyz2hkl(self, xyz: Sequence[float]) -> np.ndarray[float]:
        '''
        Calculate the reciprocal lattice coordinates (h,k,l) from the reciprocal cartesian coordinates (kx,ky,kz)
        (crystal frame, 1/angstrom, with the 2pi).
        
        Parameters
        ----------
        xyz : array_like, (...,3)
            Reciprocal space coordinates or list of thereof.
                
        Returns
        -------
        Qhkl: ndarray, (...,3)
            Miller indices or list of Miller indices.
        '''
        return np.einsum('ij,...j', np.linalg.inv(self.B), xyz)

    @ensure_shape(abc=(...,3))
    def abc2xyz(self, abc: Sequence[float]) -> np.ndarray[float]:
        '''
        Calculate Cartesian components in the crystal frame from components along unit vectors
        parallel to a, b, c, the form in which magnetic moments are published (magnetic CIF files).

        These are not the fractional coordinates (u,v,w), which count in units of a, b and c.

        Parameters
        ----------
        abc : array_like, (...,3)
            Components along a/|a|, b/|b|, c/|c|, in any unit, such as mu_B.

        Returns
        -------
        xyz : ndarray, (...,3)
            Cartesian components in the crystal frame, in the same unit.

        Examples
        --------
        >>> m_xyz = lattice.abc2xyz((1, 1, 0))
        '''
        return np.einsum('ij,...j', self._A / self.lengths, abc)
    
    #################################################################################################
    # Functionalities
    @ensure_shape(hkl1=(...,3), hkl2=(...,3))
    def get_scalar_product(self, hkl1: np.ndarray, hkl2: np.ndarray):
        """Returns the scalar product between two lists of vectors.
        
        Parameters
        ----------
        hkl1 : array_like (3) or (...,3)
            Vector or array of vectors in reciprocal space.
        hkl2 : array_like (...,3)
            List of vectors in reciprocal space.

        Returns
        -------
        ret : array_like (...)
            List of calculated scalar products between vectors.

        Notes
        -----
        Takes advantage of the `Gstar=B.T @ B` matrix. Simply does:
        `Q_hkl1 @ Gstar @ Q_hkl2 == (B @ Q_hkl1).T @ (B @ Q_hkl2) == Q_xyz1 @ Q_xyz2`.
        Where the last one is in the orthonormal coordinate frame and can be 
        directly computed.
        """
        v1v2_cosine = np.einsum('...i,ij,...j->...', hkl1, self.Gstar, hkl2)

        return v1v2_cosine

    @ensure_shape(hkl=(...,3))
    def get_Q(self, hkl: np.ndarray) -> np.ndarray:
        '''Returns the magnitude |Q| [1/A] of reciprocal lattice vectors `hkl`.
                
        Parameters
        ----------
        hkl : array_like (...,3)
            Reciprocal lattice vector in r.l.u. Signature: `h,k,l = hkl`

        Returns
        -------
        Q : array_like (...)
            The magnitude of the reciprocal lattice vectors in [1/A].
            Shape follows the input signature with reduced last dimension.


        Notes
        -----
        Calculates the Q vector from the inverse metric tensor: `Q = sqrt(hkl.T @ Gstar @ hkl)`.
        Alternative method of calculating from B matrix proved to be slower: `Q = norm(B @ hkl)`
        '''
        # return np.sqrt(np.einsum('i...,ij,j...->...', hkl, self.Gstar, hkl))
        return np.sqrt(self.get_scalar_product(hkl, hkl))
    
    @ensure_shape(hkl=(...,3))
    def get_dspacing(self, hkl: np.ndarray) -> np.ndarray:
        u"""Returns the d-spacing of a given reciprocal lattice vector.

        Parameters
        ----------
        hkl : array_like (3,...)
            Reciprocal lattice vector in r.l.u. Signature: `h,k,l = hkl`

        Returns
        -------
        d : float (,...)
            The d-spacing in A.
        """
        # DEV NOTES
        # Method with metric tensor proves to be the fastest.
        # Alternative tested was determining Q from `norm(B @ hkl)`

        return 2*np.pi / self.get_Q(hkl)

    @ensure_shape(hkl=(...,3))
    def scattering_angle(self, hkl: np.ndarray, wavelength: float) -> np.ndarray:
        u"""Returns the detector angle two-theta [degrees] for a given reciprocal
        lattice vector [rlu] and incident wavelength [A].

        Parameters
        ----------
        hkl : array_like (...,3)
            Reciprocal lattice vector in r.l.u. Signature: `h,k,l = hkl`

        wavelength : float
            Wavelength of the incident beam in Angstroem.

        Returns
        -------
        two_theta : array_like (...)
            The scattering angle two-theta in degrees.
            Shape follows the input signature with reduced last dimension.

        """
        logger.warning('This method is deprecated. Use `get_tth` instead.')

        return self.get_tth(hkl, wavelength)
    
    # Coordinate transforms
    @ensure_shape(hkl=(...,3))
    def get_tth(self, hkl: Sequence[float], wavelength: float) -> np.ndarray:
        '''Calculate the scattering angle two-theta for the reciprocal lattice coordinates `hkl`.
        
        Parameters
        ----------
        hkl : array_like
            Reciprocal lattice coordinates.
        wavelength : float
            Wavelength of the incoming wave in Angstroems.
                
        Returns
        -------
        tth: ndarray
            Scattering angles in degrees.

        Raises
        ------
        ValueError
            If the wavelength is not finite and positive, or too long to reach one of the `hkl`,
            i.e. |Q| > 4pi/wavelength.
        '''
        
        if not np.all(np.isfinite(wavelength)) or not np.all(np.greater(wavelength, 0)):
            raise ValueError(f'The wavelength must be finite and larger than 0 angstrom, got {wavelength}')

        sine = wavelength*self.get_Q(hkl)/(4*np.pi)
        if not np.all(sine <= 1 + config.tolerances.numeric):
            raise ValueError(f'Wavelength {wavelength} angstrom is too long to reach every selected hkl')

        # Rounding can put exact backscattering slightly above 1
        return 2*np.degrees(np.arcsin(np.minimum(sine, 1)))

    @ensure_shape(v1=(3,), v2=(...,3))
    def get_angle_between_planes(self, v1, v2) -> float:
        r"""Returns the angle :math:`\phi` [degrees] between two reciprocal lattice
        vectors (or planes as defined by the vectors normal to the plane).

        Parameters
        ----------
        v1 : array_like (3)
            First reciprocal lattice vector in units r.l.u. 

        v2 : array_like (...,3)
            Second reciprocal lattice vector in units r.l.u.

        Returns
        -------
        phi : float (...)
            The angle between v1 and v2 in degrees.

        Raises
        ------
        ValueError
            If v1 or one of v2 is zero.

        Notes
        -----
        Uses the `Gstar` matrix again and the fact that `Gstar = B.T @ B` such that
        `v1.Gstar.v2` is the scalar product of v1 and v2.
        Due to rounding errors the cosine(v1,v2) is clipped to [-1,1].
        """
        Q1, Q2 = self.get_Q(v1), self.get_Q(v2)
        if not np.all(Q1*Q2):
            raise ValueError('There is no angle to a zero reciprocal lattice vector')

        return np.degrees(np.arccos(np.clip(self.get_scalar_product(v1, v2) / (Q1*Q2), -1, 1)))
    
    @ensure_shape(main_qs=(...,3))
    def make_qPath(self, main_qs: list, Nqs: Union[int, list[int]], return_Qinc: bool=False) -> np.ndarray:
        '''
        Make a list of q-points along the `main_qs` with spacing defined by `Nqs`.

        Parameters
        ----------
        main_qs: array_like, (N,3)
            List of consequtive q-points along which the path is construted.
        Nqs: array_like, (M,)
            Number of q-points in total, or list of numbers that define 
            numbers of q-points in between `main_qs`.
        return_Qinc: bool, (optional)
            If true, also return an array trailing how much distance in reciprocal space
            is made with each point.

        Returns
        -------
        Qpath: ndarray, ((N-1)*M, 3)
            Points in reciprocal space [r.l.u.] along the specified path.
        Qinc: ndarray, ((N-1)*M, 3)
            Cumultative sum of distance in reciprocal space [A-1] covered after each point in `Qpath`.
        '''

        _main_qs = np.asarray(main_qs)

        if isinstance(Nqs, int):
            _Nqs = np.array([Nqs]*(len(main_qs)-1))
        elif len(Nqs) == _main_qs.shape[0]-1:
            _Nqs = np.array(Nqs)
        else:
            raise IndexError(f'List of Nqs points must be one shorter that list of main Qs. Is {len(Nqs)}, should be {len(main_qs)-1}')

        Qpath_hkl = []
        for qstart, qend, Nq in zip(_main_qs[:-1], _main_qs[1:], _Nqs):
            Qpath_hkl.append(np.linspace(qstart, qend, Nq))

        Qpath_hkl.append([_main_qs[-1]])
        Qpath_hkl = np.vstack(Qpath_hkl)


        Qpath_xyz = self.hkl2xyz(Qpath_hkl)
        Qinc1p = np.cumsum( np.linalg.norm(Qpath_xyz[1:]-Qpath_xyz[:-1], axis=1) )
        Qinc = np.concatenate(([0], Qinc1p))

        # Prep output
        ret = Qpath_hkl
        if return_Qinc:
            ret = (ret, Qinc)

        return ret
    
#######################################################################################################################
#######################################################################################################################
#######################################################################################################################

class LatticeOriented(Lattice):
    '''
    Lattice of a mounted crystal: a `Lattice` with the orientation U. Facilitates transformations between
    Cartesian and lattice coordinates as well as direct and reciprocal space.

    The lattice and its orientation are fixed once made. `replace` gives a copy with another
    orientation or other lattice parameters.

    Conventions
    -----------
    Those of `Lattice`, and (CONV-0005):

    1. The sample frame is a right-handed Cartesian frame fixed to the sample. U is a proper rotation
       from the crystal frame to the sample frame, for direct and reciprocal vectors alike:
       v_sample = U v_xyz.
    2. Two reflections o1, o2, not parallel, fix U: o1 is along +x and o2 in the xy plane with y > 0,
       so their cross product is along +z. The xy plane is the scattering plane.
    3. `xyz` is the crystal frame, as in `Lattice`. The sample frame is always called `sample`.
    4. The sample frame isn't the lab frame: the rotation on the instrument comes after U and isn't
       set here.

    Attributes
    ----------
    Those of `Lattice`, and:

    U : ndarray((3,3))
        Orientation matrix, crystal frame to sample frame.
    UA : ndarray((3,3))
        Direct basis vectors as columns, in the sample frame: r_sample = UA (u,v,w), in angstrom.
    UB : ndarray((3,3))
        Reciprocal basis vectors as columns, in the sample frame: Q_sample = UB (h,k,l), in 1/angstrom,
        with the 2pi.
    '''

    def __init__(self, lattice_pars: list[float], orientation: Union[None, tuple, np.ndarray]=None):
        '''
        Parameters
        ----------
        lattice_pars : (a, b, c, alpha, beta, gamma)
            Lattice lengths in Angstroem, lattice angles in degrees.
        
        orientation : None
            U is the identity matrix: the sample frame is the crystal frame.
        orientation : (hkl1_tuple, hkl2_tuple)
            hkl1 is put along `+x` and hkl2 in the `xy` plane, with `y > 0`. Only their
            directions matter.
        orientation : ndarray(3,3)
            U is given directly as an argument. It must be a proper rotation within
            `config.tolerances.geometric`; the nearest exact rotation is used, so that
            rounded components don't change |Q|.

        Raises `ValueError` if the two hkl are parallel or zero, if U is not a proper rotation,
        or if a value is not finite. One reflection alone doesn't fix the orientation.
        '''
        # Initialize lattice parameters from the parent
        super().__init__(lattice_pars=lattice_pars)
        
        # Own copy, so that the caller's input can't change it later
        self._orientation = None if orientation is None else np.array(orientation, dtype=float)
        self._U = self._constructU(self._orientation)
        self._UA = self._U @ self._A
        self._UB = self._U @ self._B

    def replace(self, **changes) -> 'LatticeOriented':
        '''Copy with another orientation, or with some of the lattice parameters changed.

        Parameters
        ----------
        a, b, c : float, optional
            New lengths in angstrom.
        alpha, beta, gamma : float, optional
            New angles in degrees.
        orientation : optional
            New orientation, as for a new object; `None` is the identity matrix.
            If it isn't given, the orientation is kept as it was given: two reflections
            are put in the plane again with the new lattice, a matrix U stays the same.

        Returns
        -------
        LatticeOriented
            The changed copy, checked like a new one. The object itself stays as it is.

        Examples
        --------
        >>> turned = mounted.replace(orientation=((0, 0, 1), (1, 1, 0)))
        '''
        orientation = changes.pop('orientation', self._orientation)
        return self.__class__(self._changed_parameters(changes), orientation=orientation)

    @property
    def U(self) -> np.ndarray:
        '''Orientation matrix, crystal frame to sample frame.'''
        return _read_only(self._U)

    @property
    def UA(self) -> np.ndarray:
        '''Direct basis vectors in the sample frame, as columns, in angstrom.'''
        return _read_only(self._UA)

    @property
    def UB(self) -> np.ndarray:
        '''Reciprocal basis vectors in the sample frame, as columns, in 1/angstrom.'''
        return _read_only(self._UB)

    def __repr__(self):
        rr = f'{self.__class__.__name__}('
        rr += ', '.join(f'{name}={value}' for name,value in zip(['a','b','c','alpha','beta','gamma'], 
                                                                self.lattice_parameters))
        orientation = None if self._orientation is None else self._orientation.tolist()
        rr += f', orientation={orientation})'

        return rr
        
    def _constructU(self, orientation: Union[None, np.ndarray]) -> np.ndarray:
        '''Orientation matrix U, crystal frame to sample frame (CONV-0005).

        `orientation` as for a new object. Raises `ValueError` if it doesn't give a proper rotation.
        '''
        if orientation is None:
            return np.eye(3)
        if not np.all(np.isfinite(orientation)):
            raise ValueError(f'Orientation must be finite, got {orientation.tolist()}')

        if orientation.shape == (2, 3):
            # Rows of U are the axes of the sample frame, in the crystal frame
            x, in_plane = self._directions(orientation)
            z = np.cross(x, in_plane)
            z /= np.linalg.norm(z)
            return np.array([x, np.cross(z, x), z])

        if orientation.shape == (3, 3):
            deviation = np.max(np.abs(orientation.T @ orientation - np.eye(3)))
            if deviation > config.tolerances.geometric or np.linalg.det(orientation) < 0:
                raise ValueError('Orientation matrix U is not a proper rotation: U^T U differs from 1 by up to '
                                 f'{deviation:.1e}, det U = {np.linalg.det(orientation):.6f}')
            # The nearest rotation, so that rounded components don't change |Q|
            left, _, right = np.linalg.svd(orientation)
            return left @ right

        if orientation.shape == (3,):
            raise ValueError('One reflection does not fix the orientation: a rotation about it stays free. '
                             'Give two reflections, or the matrix U.')
        raise ValueError('Orientation must be None, two reflections (2, 3) or a matrix U (3, 3), '
                         f'got the shape {orientation.shape}')

    def _directions(self, reflections: np.ndarray) -> np.ndarray:
        '''Unit vectors along two reflections (h, k, l), in the crystal frame, as rows.

        Raises `ValueError` if a reflection is zero or if they are parallel
        within `config.tolerances.geometric`.
        '''
        largest = np.max(np.abs(reflections), axis=1, keepdims=True)
        if not np.all(largest):
            raise ValueError(f'A reflection of the orientation is zero: {reflections.tolist()}')

        # Only the directions matter; dividing first keeps very short and long vectors in range
        directions = (reflections/largest) @ self._B.T
        directions /= np.linalg.norm(directions, axis=1, keepdims=True)
        if np.linalg.norm(np.cross(*directions)) <= config.tolerances.geometric:
            raise ValueError(f'The two reflections of the orientation are parallel: {reflections.tolist()}')
        return directions

    #################################################################################################
    # Coordinate transforms
    
    # The `xyz` conversions are those of `Lattice`: `xyz` is always the crystal frame.

    @ensure_shape(uvw=(...,3))
    def uvw2sample(self, uvw: Sequence[float]) -> np.ndarray[float]:
        '''
        Calculate Cartesian coordinates in the sample frame from direct lattice coordinates (u,v,w).

        Parameters
        ----------
        uvw : array_like, (...,3)
            Fractional coordinates.

        Returns
        -------
        r_sample : ndarray, (...,3)
            UA (u,v,w), in Angstrom.
        '''
        return np.einsum('ij,...j', self._UA, uvw)

    @ensure_shape(sample=(...,3))
    def sample2uvw(self, sample: Sequence[float]) -> np.ndarray[float]:
        '''
        Calculate direct lattice coordinates (u,v,w) from Cartesian coordinates in the sample frame.

        Parameters
        ----------
        sample : array_like, (...,3)
            Direct-space vector in the sample frame, in Angstrom.

        Returns
        -------
        uvw : ndarray, (...,3)
            Fractional coordinates.
        '''
        return np.einsum('ij,...j', np.linalg.inv(self._UA), sample)

    @ensure_shape(hkl=(...,3))
    def hkl2sample(self, hkl: Sequence[float]) -> np.ndarray[float]:
        '''
        Calculate Cartesian coordinates in the sample frame from reciprocal lattice coordinates (h,k,l).

        Parameters
        ----------
        hkl : array_like, (...,3)
            Reciprocal lattice coordinates, integers or not.

        Returns
        -------
        Q_sample : ndarray, (...,3)
            UB (h,k,l), in 1/Angstrom, with the 2pi.
        '''
        return np.einsum('ij,...j', self._UB, hkl)

    @ensure_shape(sample=(...,3))
    def sample2hkl(self, sample: Sequence[float]) -> np.ndarray[float]:
        '''
        Calculate reciprocal lattice coordinates (h,k,l) from Cartesian coordinates in the sample frame.

        Parameters
        ----------
        sample : array_like, (...,3)
            Reciprocal-space vector in the sample frame, in 1/Angstrom, with the 2pi.

        Returns
        -------
        hkl : ndarray, (...,3)
            Reciprocal lattice coordinates.
        '''
        return np.einsum('ij,...j', np.linalg.inv(self._UB), sample)

    #################################################################################################

    @ensure_shape(hkl=(...,3))
    def is_in_scattering_plane(self, hkl: Sequence[float]) -> Union[bool, np.ndarray]:
        '''
        Test whether the given hkl is in the scattering plane, i.e. the `xy` plane of the sample frame.

        Parameters
        ----------
        hkl : array_like, (...,3)
            Reciprocal lattice coordinates.

        Returns
        -------
        in_plane : bool or ndarray of bool, (...)
            True where |z| of Q_sample is at most `config.tolerances.geometric` times |Q|.
            Q = 0 is in the plane.
        '''
        Q_sample = self.hkl2sample(hkl)
        return np.abs(Q_sample[..., 2]) <= config.tolerances.geometric * np.linalg.norm(Q_sample, axis=-1)
