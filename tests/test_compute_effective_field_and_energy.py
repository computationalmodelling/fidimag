"""
`SimBase.compute_effective_field_and_energy` computes the field of every
interaction once and takes the energy from it (`energy_from_field`), instead
of `compute_effective_field` followed by `compute_energy`, which computes
every field twice. The chain methods (NEBM and string method) use it in their
loop over the images. It has to give what the two calls give.
"""
import numpy as np
import pytest

import fidimag
from fidimag.common import CuboidMesh
from fidimag.common.constant import k_B, mu_B
from fidimag.common.nebm_geodesic import NEBM_Geodesic


def _micro_sim():
    mesh = CuboidMesh(nx=6, ny=5, nz=2, dx=3, dy=3, dz=3, unit_length=1e-9)
    sim = fidimag.micro.Sim(mesh, name='single_pass_micro')
    sim.set_Ms(8.6e5)
    np.random.seed(3)
    sim.set_m(lambda pos: tuple(np.random.rand(3) - 0.5))
    return sim


def _atom_sim():
    mesh = CuboidMesh(nx=6, ny=5, nz=2)
    sim = fidimag.atomistic.Sim(mesh, name='single_pass_atom')
    sim.set_mu_s(2 * mu_B)
    np.random.seed(3)
    sim.set_m(lambda pos: tuple(np.random.rand(3) - 0.5))
    return sim


# Every interaction class, as in test_energy_per_cell.py
MICRO = [
    lambda: fidimag.micro.UniformExchange(1.3e-11),
    lambda: fidimag.micro.Demag(),
    lambda: fidimag.micro.SimpleDemag(),
    lambda: fidimag.micro.UniaxialAnisotropy(1e5, axis=(0, 0, 1)),
    lambda: fidimag.micro.UniaxialAnisotropy4(K1=1e5, K2=1e4, axis=(0, 0, 1)),
    lambda: fidimag.micro.ExchangeRKKY(sigma=1e-4),
    lambda: fidimag.micro.DMI(D=1e-3, dmi_type='bulk'),
    lambda: fidimag.micro.DMI(D=1e-3, dmi_type='interfacial'),
    lambda: fidimag.micro.Zeeman((0, 0, 1e4)),
]

ATOM = [
    lambda: fidimag.atomistic.UniformExchange(J=50 * k_B),
    lambda: fidimag.atomistic.Anisotropy(5 * k_B, axis=(0, 0, 1)),
    lambda: fidimag.atomistic.CubicAnisotropy(Kc=5 * k_B),
    lambda: fidimag.atomistic.DMI(D=1 * k_B),
    lambda: fidimag.atomistic.Zeeman((0, 0, 0.1)),
    lambda: fidimag.atomistic.Demag(),
    lambda: fidimag.atomistic.DemagFull(),
    lambda: fidimag.atomistic.DemagFMM(order=4, ncrit=64, theta=0.5),
]


def _per_cell(obj):
    """Micromagnetic classes keep a density, atomistic ones an energy."""
    return obj.energy_density if hasattr(obj, 'energy_density') else obj.energy


def _two_calls(sim):
    sim.compute_effective_field(0)
    field = sim.field.copy()
    energy = sim.compute_energy()
    per_cell = [_per_cell(obj).copy() for obj in sim.interactions]
    return field, energy, per_cell


def _one_pass(sim):
    energy = sim.compute_effective_field_and_energy(0)
    per_cell = [_per_cell(obj).copy() for obj in sim.interactions]
    return sim.field.copy(), energy, per_cell


def _assert_same(sim):
    field, energy, per_cell = _two_calls(sim)
    # Twice, to catch anything that only gives the right answer on its first
    # call
    for _ in range(2):
        field_1, energy_1, per_cell_1 = _one_pass(sim)
        assert np.allclose(field_1, field, rtol=1e-13, atol=0)
        assert energy_1 == pytest.approx(energy, rel=1e-12, abs=1e-40)
        for e_1, e in zip(per_cell_1, per_cell):
            assert np.allclose(e_1, e, rtol=1e-12, atol=1e-40)


@pytest.mark.parametrize('make', MICRO, ids=lambda f: f().__class__.__name__)
def test_micro_interaction(make):
    sim = _micro_sim()
    sim.add(make())
    _assert_same(sim)


@pytest.mark.parametrize('make', ATOM, ids=lambda f: f().__class__.__name__)
def test_atomistic_interaction(make):
    sim = _atom_sim()
    sim.add(make())
    _assert_same(sim)


def test_micro_all_interactions_together():
    sim = _micro_sim()
    for make in MICRO:
        sim.add(make())
    _assert_same(sim)


def test_atomistic_all_interactions_together():
    sim = _atom_sim()
    for make in ATOM:
        sim.add(make())
    _assert_same(sim)


def test_hexagonal_demag():
    from fidimag.atomistic.hexagonal_mesh import HexagonalMesh
    sim = fidimag.atomistic.Sim(HexagonalMesh(1, 4, 4), name='single_pass_hex')
    sim.set_mu_s(2 * mu_B)
    np.random.seed(3)
    sim.set_m(lambda pos: tuple(np.random.rand(3) - 0.5))
    sim.add(fidimag.atomistic.DemagHexagonal())
    _assert_same(sim)


@pytest.mark.parametrize('module', [fidimag.micro, fidimag.atomistic])
def test_time_dependent_zeeman_at_t0(module):
    sim = _micro_sim() if module is fidimag.micro else _atom_sim()
    H0 = (0, 0, 1e4) if module is fidimag.micro else (0, 0, 0.1)
    sim.add(module.TimeZeeman(H0, lambda t: np.cos(1e9 * t) + 0.5))
    _assert_same(sim)


def test_an_interaction_without_energy_from_field_falls_back():
    """A user written interaction with only compute_field and compute_energy."""
    sim = _micro_sim()
    sim.add(fidimag.micro.UniformExchange(1.3e-11))

    class Custom:
        name = 'Custom'

        def setup(self, mesh, spin, Ms, Ms_inv):
            self.spin = spin
            self.field = np.zeros(3 * mesh.n)
            self.energy = np.zeros(mesh.n)
            self.calls = 0

        def compute_field(self, t=0, spin=None):
            self.calls += 1
            self.field[:] = 2e3 * self.spin
            return self.field

        def compute_energy(self):
            self.compute_field()
            self.energy[:] = -np.sum(self.field.reshape(-1, 3) *
                                     self.spin.reshape(-1, 3), axis=1)
            self.total_energy = np.sum(self.energy)
            return self.total_energy

    sim.add(Custom())
    _assert_same(sim)


def test_nebm_band_energies_and_forces_are_unchanged():
    """The image loop of the NEBM, against the two calls image by image."""
    mesh = CuboidMesh(nx=4, ny=3, nz=1, dx=2, dy=2, dz=2, unit_length=1e-9)
    sim = fidimag.micro.Sim(mesh, name='single_pass_nebm')
    sim.set_Ms(8.6e5)
    sim.add(fidimag.micro.UniformExchange(1.3e-11))
    sim.add(fidimag.micro.DMI(3e-3, dmi_type='interfacial'))
    sim.add(fidimag.micro.UniaxialAnisotropy(4e5, axis=(0, 0, 1)))
    sim.add(fidimag.micro.Zeeman((0, 0, 1e5)))
    sim.add(fidimag.micro.Demag())
    neb = NEBM_Geodesic(sim, [(0, 0.1, 1), (1, 0.2, 0), (0, 0.1, -1)],
                        interpolations=[3, 3], spring_constant=1e4,
                        name='single_pass_nebm')
    y = neb.band.copy()

    neb.compute_effective_field_and_energy(y)
    energies, negH = neb.energies.copy(), neb.negH.copy()

    images = y.reshape(neb.n_images, -1)
    for i in range(1, neb.n_images - 1):
        sim.spin[:] = images[i]
        sim.compute_effective_field(t=0)
        field = sim.field.copy()
        energy = sim.compute_energy()
        assert energies[i] == pytest.approx(energy, rel=1e-12)
        assert np.allclose(negH.reshape(neb.n_images, -1)[i], -field,
                           rtol=1e-13, atol=0)
