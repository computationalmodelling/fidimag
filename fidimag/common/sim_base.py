import fidimag.common.helper as helper
from fidimag.common.fileio import DataSaver, DataReader

import numpy as np


class SimBase:
    """

    A class with common methods and definitions for both micromagnetic and
    atomistic simulations

    """

    def __init__(self, mesh, name):

        self.name = name
        self.mesh = mesh
        self.n = mesh.n
        self.n_nonzero = mesh.n
        self.unit_length = mesh.unit_length

        self._magnetisation = np.zeros(self.n, dtype=np.float64)
        # Inverse magnetisation
        self._magnetisation_inv = np.zeros(self.n, dtype=np.float64)

        self.spin = np.ones(3 * self.n, dtype=np.float64)
        self._pins = np.zeros(self.n, dtype=np.int32)
        self.field = np.zeros(3 * self.n, dtype=np.float64)
        self._skx_number = np.zeros(self.n, dtype=np.float64)
        self.interactions = []

        # This is for old C files codes using the xperiodic variables
        try:
            self.xperiodic, self.yperiodic, self.zperiodic = mesh.periodicity
        except ValueError:
            self.xperiodic, self.yperiodic = mesh.periodicity

        # To save the simulation data: ----------------------------------------
        # TODO: The defined lambda fn are inefficient since Heff is computed
        # It would be better to pass the value directly to the class, or
        # define a dictionary in the class that is updated every time
        self.data_saver = DataSaver(self, name + '.txt')

        self.data_saver.entities['E_total'] = {
            'unit': '<J>',
            'get': lambda sim: self.compute_energy(),
            'header': 'E_total'}

        self.data_saver.entities['m_error'] = {
            'unit': '<>',
            'get': lambda sim: self.compute_spin_error(),
            'header': 'm_error'}

        self.data_saver.update_entity_order()

        # ---------------------------------------------------------------------

    def set_m(self, m0=(1, 0, 0),
              normalise=True):
        """
        Set the magnetisation/spin three dimensional vector field profile.

        Parameters
        ----------
        m0
            The profile, specified in any of these ways:

            - A 3 element tuple or list, to give every spin the same
              direction.

            - A function returning a 3 element list, for a spatially
              dependent vector field. For example, a magnetisation that
              depends on the x position::

                  def m_profile(r):
                      if r[0] > 2:
                          return (0, 0, 1)
                      else:
                          return (0, 0, -1)

            - An array with ``3 * n`` elements, holding the spin directions
              in the order::

                  [mx_0 my_0 mz_0 mx_1 my_1 ... mx_n my_n mz_n]

              where n is the number of mesh nodes, following the same order
              as the mesh coordinates array.

            - An array previously saved to a numpy file, loaded with
              ``numpy.load``.

        normalise
            Normalise the field to unit length after setting it.
        """

        self.spin[:] = helper.init_vector(m0, self.mesh, 3, normalise)

        # TODO: carefully checking and requires to call set_mu first

        # Set the magnetisation/spin direction to (0, 0, 0) for sites
        # with no material, i.e. M_s = 0 or mu_s = 0
        # TODO: Check for atomistic and micromagnetic cases
        self.spin.shape = (-1, 3)
        for i in range(self.spin.shape[0]):
            if self._magnetisation[i] == 0:
                self.spin[i, :] = 0
        self.spin.shape = (-1,)

        # Set the initial state for the Sundials integrator using the
        # spins array
        # Minimiser methods do not have integrator
        try:
            self.driver.integrator.set_initial_value(self.spin, self.driver.t)
        except AttributeError:
            pass

    def get_pins(self):
        """
        Returns the array with pinned spins in the sample:
        sites with 0 are unpinned and sites with 1 are pinned. The order
        of the array follows the same order than the mesh coordinates
        """
        return self._pins

    def set_pins(self, pin):
        """
        A scalar field with values 1 or 0, to specify mesh/lattice sites with
        pinned or unpinned magnetic moments, respectively.

        Parameters
        ----------
        pin
            The pinned sites, specified in any of these ways:

            - A function returning 1 or 0 depending on the spatial
              coordinates. For example, to pin the spins in a range in the x
              direction::

                  def pin_profile(r):
                      if r[0] > 2 and r[0] < 4:
                          return 1
                      else:
                          return 0

            - An array with n elements (1 or 0), holding the pinned/unpinned
              values in the same order as the mesh coordinates array.

            - An array previously saved to a numpy file, loaded with
              ``numpy.load``.
        """
        self._pins[:] = helper.init_scalar(pin, self.mesh)

        # Sites with no material, i.e. Mu_s or mu_s equal to zero,
        # will be pinned
        for i in range(len(self._magnetisation)):
            if self._magnetisation[i] == 0.0:
                self._pins[i] = 1

    pins = property(get_pins, set_pins)



    def set_alpha(self, alpha):
        self.driver.alpha = alpha

    def get_alpha(self, alpha):
        return self.driver.alpha

    alpha = property(get_alpha, set_alpha)

    def add(self, interaction, save_field=False):
        """
        Add an interaction from one of the Energy subclasses. By default,
        the average energy of the added interaction is saved to the
        data file when relaxing the system

        Parameters
        ----------
        save_field
            Set True to save the average values of this

            interaction field when relaxing the system

        """

        # magnetisation is Ms for the micromagnetic Sim class, and it is
        # mu_s for the atomistic Sim class
        interaction.setup(self.mesh, self.spin,
                          self._magnetisation,
                          self._magnetisation_inv
                          )

        # TODO: FIX  --> ??
        # When adding an interaction that was previously added, using
        # the same name, append a '_2' to the new interaction name (?)
        for i in self.interactions:
            if i.name == interaction.name:
                interaction.name = i.name + '_2'

        self.interactions.append(interaction)

        # Specify a name for the energy of the interaction, which will
        # appear in a file with saved values
        # When saving the energy values, we call the compute_energy() method
        # from the (micromagnetic/atomistic) Energy class (overhead?)
        energy_name = 'E_{0}'.format(interaction.name)
        self.data_saver.entities[energy_name] = {
            'unit': '<J>',
            'get': lambda sim: sim.get_interaction(interaction.name).compute_energy(),
            'header': energy_name}

        # Save the average values of the interaction vector field components
        if save_field:
            fn = '{0}'.format(interaction.name)
            self.data_saver.entities[fn] = {
                'unit': '<>',
                'get': lambda sim: sim.get_interaction(interaction.name).average_field(),
                'header': ('%s_x' % fn, '%s_y' % fn, '%s_z' % fn)}

        self.data_saver.update_entity_order()

    def get_interaction(self, name):
        """
        Returns an instance of a magnetic interaction previously added
        to the simulation, using the corresponding interaction name as
        a string
        """
        for interaction in self.interactions:
            if interaction.name == name:
                return interaction
        else:
            raise ValueError("Failed to find the interaction with name '{0}', "
                             "available interactions: {1}.".format(
                                 name, [x.name for x in self.interactions]))

    def remove(self, name):
        """
        Removes an interaction from a simulation.

        This is useful because it reduces the run-time
        if the interaction calculation time is substantial.
        """

        interaction = None
        # First we remove it from the list of interactions
        print(self.interactions)
        for i, intn in enumerate(self.interactions):
            print(intn.name)
            if intn.name == name:
                interaction = self.interactions.pop(i)
                break

        if not interaction:
            raise ValueError("Could not find the "
                             "interaction with name {}".format(name))

        # Next, we need to change the data saver entities.
        # We don't want to remove the relevant interaction
        # completely because if this is done, the table
        # would be incorrect. What we need to do is therefore
        # replace the lambda functions with dummy ones which
        # just return zeros; for example.if no Zeeman intn then
        # the Zeeman energy and field are zero anyway.
        self.data_saver.entities['E_{}'.format(name)]['get'] = lambda sim: 0
        # We don't save field by default, so need to check if
        # save field is selected. Easiest just to use a try/except
        # block here; not a performance critical function.
        try:
            self.data_saver.entities[name]['get'] = \
                lambda sim: np.array([0.0, 0.0, 0.0])
        except:
            pass

    def skyrmion_number(self):
        pass

    def spin_at(self, i, j, k):
        """
        Returns the x,y,z components of a spin in the [i, j, k]
        position of the mesh, where i,j,k are integer indexes. The index
        ordering is specified in the mesh class.
        """

        i1 = 3 * self.mesh.index(i, j, k)

        # print self.spin.shape,nxy,nx,i1,i2,i3
        return np.array([self.spin[i1],
                         self.spin[i1 + 1],
                         self.spin[i1 + 2]])

    def add_monitor_at(self, i, j, k, name='p'):
        """
        Save site spin with index (i,j,k) to txt file.
        """

        self.data_saver.entities[name] = {
            'unit': '<>',
            'get': lambda sim: sim.spin_at(i, j, k),
            'header': (name + '_x', name + '_y', name + '_z')}

        self.data_saver.update_entity_order()

    def spin_length(self):
        """
        Returns an array with the length of every spin in the mesh. The
        order is given by the mesh.coordinates order
        """
        self.spin.shape = (-1, 3)
        length = np.sqrt(np.sum(self.spin ** 2, axis=1))
        self.spin.shape = (-1,)
        return length

    def compute_spin_error(self):
        length = self.spin_length() - 1.0
        length[self._pins > 0] = 0
        return np.max(abs(length))

    def compute_average(self):
        """
        Compute the average values of the 3 components of the magnetisation
        vector field
        """
        self.spin.shape = (-1, 3)
        average = np.sum(self.spin, axis=0) / self.n_nonzero
        self.spin.shape = (3 * self.n)
        return average

    def compute_energy(self):
        """
        Compute the total energy of the magnetic system
        """
        energy = 0

        for obj in self.interactions:
            energy += obj.compute_energy()

        return energy

    def compute_effective_field_and_energy(self, t=0):
        """
        Compute the effective field, into `self.field`, and return the total
        energy, computing the field of every interaction once

        Calling `compute_effective_field` and then `compute_energy` computes
        every field twice, since each interaction's `compute_energy` computes
        its field again. This method takes the energy of each interaction
        from the field it has just computed (`energy_from_field`), which
        halves the cost for callers that need both at every step, such as
        the loop over the images in the chain methods (NEBM and the string
        method). An interaction without `energy_from_field` falls back to
        `compute_energy`.

        Parameters
        ----------
        t
            Time at which the fields are computed

        Returns
        -------
        float
            The total energy, as `compute_energy` returns it
        """
        self.field[:] = 0
        energy = 0

        for obj in self.interactions:
            self.field += obj.compute_field(t)
            if hasattr(obj, 'energy_from_field'):
                energy += obj.energy_from_field()
            else:
                energy += obj.compute_energy()

        return energy

    def get_field_array(self, interaction):
        """
        Returns the field array corresponding to the interaction given:

        e.g.

            compute_interaction_field('Demag')

        returns a numpy array containing the Demag field.
        """
        field = self.get_interaction(interaction)
        # Copy here to avoid destroying the field accidentally
        # e.g. through reshaping
        f = field.field.copy()
        return f
