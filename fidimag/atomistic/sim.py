from .llg import LLG
from .sllg import SLLG
from .llg_stt import LLG_STT
from .llg_stt_cpp import LLG_STT_CPP
from fidimag.common.steepest_descent import SteepestDescent
from fidimag.common.hubert_minimiser import HubertMinimiser
from .cmf import ClassicalMeanField
# from .minimiser import Minimiser

import fidimag.common.skyrmion_number
import fidimag.common.helper as helper
import fidimag.extensions.clib as clib
import numpy as np

from fidimag.common.sim_base import SimBase

KNOWN_DRIVERS = {'llg': LLG,
                 'sllg': SLLG,
                 'llg_stt': LLG_STT,
                 'llg_stt_cpp': LLG_STT_CPP,
                 'steepest_descent': SteepestDescent,
                 'hubert_minimiser': HubertMinimiser,
                 'cmf': ClassicalMeanField,
                 # 'minimiser': Minimiser
                 }


class Sim(SimBase):
    """
    The Simulation class for an atomistic simulation

    Parameters
    ----------
    mesh
        For a square mesh, use an instance of CuboidMesh,

        from fidimag.common

        For a hexagonal mesh, use an instance of Hexagonalmesh from
        fidimag.atomistic

    Parameters
    ----------
    name
        A string with the simulation name
    driver
        A string with one of the following drivers to evolve:

        the micromagnetic system:

        ::

            llg         - (default) the Landau-Lifshitz-Gilbert
                          equation
            llg_stt     - LLG w. spin transfer torque
            llg_stt_cpp - LLG w. spin transfer torque perpendicular
                          to the plane (?)

        ** Most of the methods inherit from the Base Simulation
        class that can be found in the common folder

    """

    def __init__(self, mesh, name='unnamed', driver='llg',
                 # Integrator arguments:
                 integrator='cvode_bdf',
                 use_jac=False
                 ):

        super().__init__(mesh, name)

        # We should change this:
        self._micromagnetic = False

        # Magnetic moments definitions:
        # self._mu_s = np.zeros(self.n, dtype=np.float64)
        # David: Be careful to change these references to the common
        # magnetisation array
        self._mu_s = self._magnetisation
        # Remember this is a 3 * n array:
        self._mu_s_inv = self._magnetisation_inv

        # This is only for old C files using the xperiodic variable
        (self.xperiodic,
         self.yperiodic) = mesh.periodicity[0], mesh.periodicity[1]

        # Here we link one of the drivers to evolve the LLG equation
        if driver not in KNOWN_DRIVERS:
            raise NotImplementedError("""Driver '{}' is not implemented.
                                      Valid choices: one of '{}'.""".format(driver,
                                                                            KNOWN_DRIVERS.keys())
                                      )

        self.driver = KNOWN_DRIVERS[driver](self.mesh,
                                            self.spin,
                                            self._mu_s,
                                            self._mu_s_inv,
                                            self.field,
                                            self._pins,
                                            self.interactions,
                                            self.name,
                                            self.data_saver,
                                            integrator=integrator,
                                            use_jac=use_jac
                                            )

        # Some references to functions in the corresponding driver classes
        # that can be accessed through the Simulation class
        self.relax = self.driver.relax
        self.compute_effective_field = self.driver.compute_effective_field
        self.save_vtk = self.driver.save_vtk
        self.save_m = self.driver.save_m
        self.save_skx = self.driver.save_skx

    # -------------------------------------------------------------------------

    def get_mu_s(self):
        """
        Returns the array with the magnetic moments values per lattice site
        """
        return self._mu_s

    def set_mu_s(self, value):
        """

        Set the magnetic moments values of the system as a uniform or spatially
        dependent scalar field, where values are in J / T. It is recommended to
        set values in Bohr magneton units and to use the
        fidimag.common.constant.mu_B magnitude (see example). Mesh sites with
        no material can be specified with a magnetic moment of zero magnitude.
        Samples with different materials can be specified with different
        magnetic moments in specific regions of the system.

        Parameters
        ----------
        value
            The magnetic moments, specified in any of these ways:

            - A float in J / T, for a homogeneous single material sample. It
              is recommended to use Bohr magneton units, taking the constant
              from the ``constant`` library in ``fidimag.common``::

                  import fidimag.common.constant as const

                  mu_s = 2 * const.mu_B

            - A function of the spatial coordinates returning values in
              J / T. For example, a 2 nm wide cylinder centred at
              (x, y) = (1, 1), with the mesh unit_length set to 1e-9::

                  import fidimag.common.constant as const
                  mu_s = 2 * const.mu_B

                  def mu_s_profile(r):
                      if (r[0] - 1) ** 2 + (r[1] - 1) ** 2 <= 1 ** 2:
                          return mu_s
                      else:
                          return 0

                  Sim.set_mu_s(mu_s_profile)

            - An array with n values, in the same order as the mesh
              coordinates array.

            - An array previously saved to a numpy file, loaded with
              ``numpy.load``.

        """

        self._mu_s[:] = helper.init_scalar(value, self.mesh)

        positive = self._mu_s > 0.0
        self._mu_s_inv[positive] = 1.0 / self._mu_s[positive]

        # We moved this variable to the micro_driver class
        self.n_nonzero = int(np.count_nonzero(positive))

        zero = self._mu_s == 0.0
        self._pins[zero] = 1

        # Set the neighbour index to -1 for sites with mu_s = 0. Done as one
        # vectorised pass over the neighbours array rather than, as before,
        # one full-array scan per zero-mu_s site: that was O(n_zero * n) and
        # made this unusable for patterned/sparse samples with many empty
        # sites, where n_zero is a large fraction of n.
        neighbours = self.mesh.neighbours
        valid = neighbours >= 0
        targets_zero_site = np.zeros_like(neighbours, dtype=bool)
        targets_zero_site[valid] = zero[neighbours[valid]]
        neighbours[targets_zero_site] = -1

        # TODO: Check if this is necessary here, it is only defined
        # for the LLG STT in the drivers
        self.driver.mu_s_const = np.max(self._mu_s)

        # David Tue 19 Jun 2018
        # Since the scaling variables in the HexagonalDemag class depend on
        # mu_s, the safest way to avoid breaking the code is to update the
        # variables here in case mu_s changes. Same for normal demag, on any
        # mesh: it was updated only on a hexagonal one, and with a scale that
        # the simulation does not have, so that a mu_s set after the demag was
        # added was not seen by it
        for inter in self.interactions:
            if isinstance(inter, fidimag.atomistic.DemagHexagonal):
                inter.mu_s_scale = self._mu_s * inter.scale
                inter.scalar2cuboid(inter.mu_s_scale, inter.mu_s_scale_c)

            elif isinstance(inter, fidimag.atomistic.Demag):
                inter.mu_s_scale = self._mu_s * inter.scale

    mu_s = property(get_mu_s, set_mu_s)

    def skyrmion_number(self, method='FiniteSpinChirality'):
        """
        Calculate the skyrmion number using different methods:

        method      :: 'FiniteSpinChirality', 'BergLuscher'

        which are specifically defined for discrete spin lattices.

        Calling this function will fill the _skx_number array with the skyrmion
        number density per lattice site.

        It is important to mention that this calculation only works for a
        2D layer in the XY plane.

        See the corresponding C code at fidimag/atomistic/lib/util.c for a
        detailed documentation about the methods.

        """
        nx = self.mesh.nx
        ny = self.mesh.ny
        nz = self.mesh.nz

        if method == 'FiniteSpinChirality':
            if self.mesh.mesh_type == 'cuboid':
                number = clib.compute_skyrmion_number(
                    self.spin, self._skx_number, nx, ny, nz,
                    self.mesh.neighbours, self.mesh.n_ngbs)
            else:
                raise ValueError('FiniteSpinChirality method only'
                                 ' defined for cuboid meshes')

        elif method == 'BergLuscher':
            number = clib.compute_skyrmion_number_BergLuscher(
                self.spin, self._skx_number, nx, ny, nz,
                self.mesh.neighbours, self.mesh.n_ngbs)
        else:
            raise ValueError('Specify a valid method')

        return number

    skyrmion_number_slice = fidimag.common.skyrmion_number.skyrmion_number_slice
    skyrmion_number_lee = fidimag.common.skyrmion_number.skyrmion_number_lee
