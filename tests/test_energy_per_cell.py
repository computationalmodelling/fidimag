"""
Every interaction reports the same thing per cell and in `total_energy`.

In the micromagnetic classes `energy_density[i]` is the energy density of cell
`i` in J / m^3, and `total_energy` is their sum times the cell volume. In the
atomistic ones `energy[i]` is the energy of site `i` in joules, and
`total_energy` is their sum. Before this was pinned down the micromagnetic
array was a density in most classes, an already weighted energy in
`micro/demag.py`, and nothing at all in `micro/zeeman.py`, which never wrote to
it; two of the atomistic demagnetising classes returned a total without ever
storing it. Anything summing or differencing per cell energies across
interactions was silently wrong.
"""
import numpy as np
import pytest

import fidimag
from fidimag.common import CuboidMesh
from fidimag.common.constant import k_B, mu_B


Ms = 8.6e5
A = 1.3e-11
Ku = 1e5
D = 1e-3


def _micro_sim():
    mesh = CuboidMesh(nx=6, ny=5, nz=2, dx=3, dy=3, dz=3, unit_length=1e-9)
    sim = fidimag.micro.Sim(mesh, name='per_cell_micro')
    sim.set_Ms(Ms)
    np.random.seed(3)
    sim.set_m(lambda pos: tuple(np.random.rand(3) - 0.5))
    return sim


def _atom_sim():
    mesh = CuboidMesh(nx=6, ny=5, nz=2)
    sim = fidimag.atomistic.Sim(mesh, name='per_cell_atom')
    sim.set_mu_s(2 * mu_B)
    np.random.seed(3)
    sim.set_m(lambda pos: tuple(np.random.rand(3) - 0.5))
    return sim


MICRO = [
    lambda: fidimag.micro.UniformExchange(A),
    lambda: fidimag.micro.Demag(),
    lambda: fidimag.micro.SimpleDemag(),
    lambda: fidimag.micro.UniaxialAnisotropy(Ku, axis=(0, 0, 1)),
    lambda: fidimag.micro.UniaxialAnisotropy4(K1=Ku, K2=0.1 * Ku,
                                              axis=(0, 0, 1)),
    lambda: fidimag.micro.ExchangeRKKY(sigma=1e-4),
    lambda: fidimag.micro.DMI(D=D, dmi_type='bulk'),
    lambda: fidimag.micro.DMI(D=D, dmi_type='interfacial'),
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


MICRO_DV = 27e-27  # cell volume of _micro_sim


def _check(sim, make, per_cell_name, factor):
    interaction = make()
    sim.add(interaction)
    total = interaction.compute_energy()

    assert isinstance(total, float) or np.isscalar(total), (
        '%s returned %r rather than a total'
        % (interaction.name, type(total)))
    per_cell = getattr(interaction, per_cell_name)
    assert per_cell.shape == (sim.mesh.n,)
    assert np.all(np.isfinite(per_cell))
    assert np.abs(per_cell).max() > 0
    assert interaction.total_energy == pytest.approx(total, rel=1e-12)
    assert np.sum(per_cell) * factor == pytest.approx(total, rel=1e-10,
                                                      abs=1e-30)

    # The field routines, and asking again, leave the same quantity there
    before = per_cell.copy()
    interaction.compute_field()
    for _ in range(2):
        assert interaction.energy_from_field() == pytest.approx(total,
                                                                rel=1e-12)
    assert np.allclose(getattr(interaction, per_cell_name), before,
                       rtol=1e-12, atol=0)
    return total


@pytest.mark.parametrize('make', MICRO,
                         ids=lambda f: f().__class__.__name__)
def test_micro_energy_sums_to_the_total(make):
    sim = _micro_sim()
    _check(sim, make, 'energy_density', MICRO_DV)
    # One array only, so that no unit is left to guess
    assert not hasattr(sim.interactions[0], 'energy')


@pytest.mark.parametrize('make', ATOM,
                         ids=lambda f: f().__class__.__name__)
def test_atomistic_energy_sums_to_the_total(make):
    _check(_atom_sim(), make, 'energy', 1)


def test_driver_total_matches_the_sum_over_cells():
    """The whole point: per cell energies can be added across interactions."""
    sim = _micro_sim()
    sim.add(fidimag.micro.UniformExchange(A))
    sim.add(fidimag.micro.Demag())
    sim.add(fidimag.micro.UniaxialAnisotropy(Ku, axis=(0, 0, 1)))
    sim.add(fidimag.micro.Zeeman((0, 0, 1e4)))

    per_cell = np.zeros(sim.mesh.n)
    total = 0.0
    for obj in sim.driver.interactions:
        total += obj.compute_energy()
        per_cell += obj.energy_density * MICRO_DV

    assert np.sum(per_cell) == pytest.approx(total, rel=1e-10)
    assert sim.compute_energy() == pytest.approx(total, rel=1e-10)


def test_hexagonal_demag_energy_sums_to_the_total():
    """The hexagonal demagnetising class also returned a total it never kept."""
    from fidimag.atomistic.hexagonal_mesh import HexagonalMesh
    mesh = HexagonalMesh(1, 4, 4)
    sim = fidimag.atomistic.Sim(mesh, name='per_cell_hex')
    sim.set_mu_s(2 * mu_B)
    np.random.seed(3)
    sim.set_m(lambda pos: tuple(np.random.rand(3) - 0.5))
    demag = fidimag.atomistic.DemagHexagonal()
    sim.add(demag)

    total = demag.compute_energy()
    assert np.isscalar(total)
    assert demag.total_energy == pytest.approx(total, rel=1e-12)
    assert np.sum(demag.energy) == pytest.approx(total, rel=1e-10, abs=1e-30)


def test_field_is_current_after_compute_energy():
    """
    `compute_energy` leaves `field` at the current spins, not the previous.

    The drivers assemble the effective field by calling `compute_energy` on
    each interaction and then reading its `field`, so anything that reports an
    energy without refreshing its field contributes the field of whatever
    configuration came before. Both atomistic demagnetising classes did that,
    which left the atomistic minimiser relaxing against a demagnetising field
    it never recomputed.
    """
    mesh = CuboidMesh(nx=8, ny=6, nz=1, dx=0.5, dy=0.5, dz=0.5,
                      unit_length=1e-9)
    sim = fidimag.atomistic.Sim(mesh, name='field_current')
    sim.set_mu_s(2 * mu_B)
    np.random.seed(1)
    sim.set_m(lambda pos: tuple(np.random.rand(3) - 0.5))
    demag = fidimag.atomistic.Demag()
    sim.add(demag)

    demag.compute_field()
    stale = demag.field.copy()
    assert np.abs(stale).max() > 1e-3, 'demag too weak to detect a lag'

    np.random.seed(9)
    sim.set_m(lambda pos: tuple(np.random.rand(3) - 0.5))
    demag.compute_energy()
    after = demag.field.copy()
    truth = demag.compute_field().copy()

    assert not np.allclose(stale, truth), 'the two states must differ'
    assert np.allclose(after, truth)


def test_driver_effective_field_is_right_on_the_first_call():
    """The same thing, through the path the minimisers actually use."""
    mesh = CuboidMesh(nx=8, ny=6, nz=1, dx=0.5, dy=0.5, dz=0.5,
                      unit_length=1e-9)
    sim = fidimag.atomistic.Sim(mesh, name='drv_field',
                                driver='hubert_minimiser')
    sim.set_mu_s(2 * mu_B)
    np.random.seed(1)
    sim.set_m(lambda pos: tuple(np.random.rand(3) - 0.5))
    sim.add(fidimag.atomistic.UniformExchange(J=50 * k_B))
    sim.add(fidimag.atomistic.Demag())

    driver = sim.driver
    driver.compute_effective_field()
    assembled = driver.field.copy()

    fresh = np.zeros_like(assembled)
    for obj in driver.interactions:
        fresh += obj.compute_field()

    assert np.allclose(assembled, fresh)


@pytest.mark.parametrize('module', ['micro', 'atomistic'])
def test_hubert_site_energies_are_in_joules(module):
    """The minimiser adds densities (micro) and energies (atomistic) as J."""
    if module == 'micro':
        mesh = CuboidMesh(nx=6, ny=5, nz=2, dx=3, dy=3, dz=3, unit_length=1e-9)
        sim = fidimag.micro.Sim(mesh, name='hubert_cells_micro',
                                driver='hubert_minimiser')
        sim.set_Ms(Ms)
        makes = MICRO
    else:
        mesh = CuboidMesh(nx=6, ny=5, nz=2)
        sim = fidimag.atomistic.Sim(mesh, name='hubert_cells_atom',
                                    driver='hubert_minimiser')
        sim.set_mu_s(2 * mu_B)
        makes = ATOM
    np.random.seed(3)
    sim.set_m(lambda pos: tuple(np.random.rand(3) - 0.5))
    for make in makes:
        sim.add(make())

    sim.driver.compute_effective_field()
    assert sim.driver.totalE == pytest.approx(sim.compute_energy(), rel=1e-12)
    assert np.sum(sim.driver.cellE) == pytest.approx(sim.driver.totalE,
                                                     rel=1e-10)
