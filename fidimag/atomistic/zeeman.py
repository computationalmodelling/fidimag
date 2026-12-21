import numpy as np
import fidimag.common.helper as helper
from .energy import Energy


class Zeeman(Energy):

    r"""
    A time independent external magnetic field that can be space dependent.
    The field energy is computed as::

                  __   ->       ->
         E =  -  \    \mu_i  *  B_i
                 /__
                  i

    where mu_i = g \mu_B S_i is the magnetic moment vector at the i-th lattice
    site, g is the Lande factor, \mu_B the Bohr magneton, S_i the average total
    spin vector at the i-th site and B_i the bias field vector at the i-th
    site, given in Tesla units.

    Parameters
    ----------
    name
        Interaction name

    Examples
    --------

    If the field is homogeneous, it can be specified in a simulation object
    *Sim* as

            Sim.add(Zeeman((B_x, B_y, B_z)))

    Otherwise, it can be specified as any Fidimag vector field, passing a
    function or an array. For example, a space dependent field function that
    changes linearly in the x-direction, and only has a x-component, can be
    defined as::

        def my_Zeeman_field(pos):
            B = 0.01  # T
            return (B * pos[0], 0, 0)

        # Add field to Simulation object
        Sim.add(Zeeman(my_Zeeman_field))

    For a hysteresis loop, the field can be updated using the *update_field*
    function. For an already defined simulation object *Sim*, it is updated as

        Sim.get_interaction('Zeeman').update_field(new_field)

    where new_field is a 3-tuple, and array or a function, as shown before.
    It is recommended to reset the integrator with *Sim.reset_integrator()*
    to start a new relaxation after updating the field.

    """

    def __init__(self, B0, name='Zeeman'):
        self.B0 = B0
        self.name = name
        self.jac = False

    def setup(self, mesh, spin, mu_s, mu_s_inv):
        # The base class provides `energy` and the rest of the common
        # attributes; only the field is particular to this class
        super().setup(mesh, spin, mu_s, mu_s_inv)

        self.field[:] = helper.init_vector(self.B0, self.mesh)

    def update_field(self, B0):
        self.B0 = B0
        self.field[:] = helper.init_vector(self.B0, self.mesh)

    def compute_field(self, t=0, spin=None):
        return self.field

    def average_field(self):
        # Remember that fields are: [fx0, fy0, fz0, fx1, fy1, fz1, fx2, ...]
        # So we jump in steps of 3 starting from the 0, 1 and 2nd elements
        hx = self.field[::3]
        hy = self.field[1::3]
        hz = self.field[2::3]
        return np.array([np.average(hx), np.average(hy), np.average(hz)])

    def compute_energy(self):
        # The field is not computed again: TimeZeeman keeps the field of the
        # time it was last evaluated at, which compute_field() would reset to
        # t = 0
        return self.energy_from_field()

    def energy_from_field(self):
        """
        Energy from the field that the last call to `compute_field` left,
        without computing it again: see `Energy.energy_from_field`
        """

        # m . H per site (einsum: see the micromagnetic Zeeman)
        mH = np.einsum('ij,ij->i', self.field.reshape(-1, 3),
                       self.spin.reshape(-1, 3))
        self.energy[:] = -mH * self.mu_s
        self.total_energy = np.sum(self.energy)

        return self.total_energy


class TimeZeeman(Zeeman):

    """
    The time dependent external field, also can vary with space
    """

    def __init__(self, B0, time_fun, name='TimeZeeman'):
        self.B0 = B0
        self.time_fun = time_fun
        self.name = name
        self.jac = False

    def setup(self, mesh, spin, mu_s, mu_s_inv):
        super().setup(mesh, spin, mu_s, mu_s_inv)
        self.H_init = self.field.copy()

    def compute_field(self, t=0):
        self.field[:] = self.H_init[:] * self.time_fun(t)
        return self.field
