import numpy as np

#from constant import mu_0


class Energy:

    """

    An abstract class to implement the basic functions such as setup for atomic
    dynamics.

    """

    def setup(self, mesh, spin, mu_s, mu_s_inv):
        self.mesh = mesh
        self.dx = mesh.dx * mesh.unit_length
        self.dy = mesh.dy * mesh.unit_length
        self.dz = mesh.dz * mesh.unit_length
        self.nx = mesh.nx
        self.ny = mesh.ny
        self.nz = mesh.nz
        self.spin = spin
        self.n = mesh.n
        self.n_ngbs = mesh.n_ngbs
        self.mesh_type = mesh.mesh_type

        self.total_energy = 0
        self.mu_s = mu_s

        self.field = np.zeros(3 * self.n, dtype=np.float64)
        self.energy = np.zeros(mesh.n, dtype=np.float64)
        self.total_energy = 0.0

        self.mu_s_inv = mu_s_inv

        self.xperiodic, self.yperiodic = (mesh.periodicity[0],
                                          mesh.periodicity[1])
        self.neighbours = mesh.neighbours

        try:
            self.coordinates = self.mesh.coordinates
        except:
            self.coordinates = np.array(self.mesh.pos)

    def compute_field(self, t=0):

        return 0

    def compute_energy(self):
        """
        Energy of the whole system, and of every site

        Fills `self.energy` with the energy of each site, in joules, and sets
        `self.total_energy` to their sum. The two are kept in that relation by
        every interaction class, atomistic and micromagnetic, so that a per
        site energy can be summed or differenced without knowing which
        interaction produced it.

        Returns
        -------
        float
            `self.total_energy`
        """
        # since we are not always calling this function, so it's okay to call
        # compute_field again
        self.compute_field()

        return self.energy_from_field()

    def energy_from_field(self):
        """
        Energy of the whole system, and of every site, from the field that
        the last call to `compute_field` left

        Does what `compute_energy` does without computing the field again,
        for a caller that has just computed it, such as
        `SimBase.compute_effective_field_and_energy`. It has to follow a call
        to `compute_field` at the current spins.

        Returns
        -------
        float
            `self.total_energy`
        """
        self.total_energy = np.sum(self.energy)

        return self.total_energy
