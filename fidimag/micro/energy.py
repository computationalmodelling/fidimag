import numpy as np


class Energy:

    """
    An abstract class to implement the basic functions such as setup in micromagnetics.
    """

    def setup(self, mesh, spin, Ms, Ms_inv):
        self.mesh = mesh
        self.dx = mesh.dx * mesh.unit_length
        self.dy = mesh.dy * mesh.unit_length
        self.dz = mesh.dz * mesh.unit_length
        self.dxyz = self.dx * self.dy * self.dz
        self.nx = mesh.nx
        self.ny = mesh.ny
        self.nz = mesh.nz
        self.spin = spin
        self.n = mesh.n

        self.field = np.zeros(3 * mesh.n)
        # Energy density of each cell, in J / m^3. Up to date after
        # compute_energy; compute_field alone updates it only in the classes
        # whose C routine gives it with the field (not in Zeeman and the
        # demagnetising classes)
        self.energy_density = np.zeros(mesh.n)
        self.total_energy = 0
        self.Ms = Ms
        self.Ms_inv = Ms_inv

        # For old code compatibility
        self.xperiodic, self.yperiodic, self.zperiodic = mesh.periodicity

        self.neighbours = mesh.neighbours

    def compute_field(self, t=0):

        return 0

    # WARNING:this should be time-dependent in compute_field
    def compute_energy(self):
        """
        Energy of the whole sample, in joules

        Fills `self.energy_density` with the energy density of each cell, in
        J / m^3, and sets `self.total_energy` to their sum times the cell
        volume. Every micromagnetic interaction class follows this, so the
        densities of different interactions can be added. (The atomistic
        classes have no cell volume: there `energy` is the energy of each
        site, in joules.)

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
        Energy of the whole sample, in joules, from the field that the last
        call to `compute_field` left

        Does what `compute_energy` does without computing the field again,
        for a caller that has just computed it, such as
        `SimBase.compute_effective_field_and_energy`. It has to follow a call
        to `compute_field` at the current spins.

        Returns
        -------
        float
            `self.total_energy`
        """
        self.total_energy = np.sum(self.energy_density) * self.dxyz

        return self.total_energy
