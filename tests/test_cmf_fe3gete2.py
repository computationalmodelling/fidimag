"""
The mean-field driver against published spin states of Fe3GeTe2
(Birch et al., Nat. Commun. 13, 3035 (2022)).

cmf_fe3gete2.npz has two states of the data of the paper, a lattice with 13
skyrmions at beta = 0.5 and two consecutive fields (doi:10.5281/zenodo.6346695,
CC BY 4.0, folder dmi_0.2), and the anisotropy of every site: 2.5 with the
disorder of 1% of the paper, obtained from another state, the saturated one at
h = -15. Energies are in units of k_B x 1 K, so that T = 1 / beta.
"""
import os

import numpy as np
import pytest
from scipy.sparse import csr_array

import fidimag.common.constant as const
from fidimag.atomistic import DMI, Exchange, Sim, Zeeman
from fidimag.atomistic.energy import Energy
from fidimag.atomistic.hexagonal_mesh import HexagonalMesh

kB, MU = const.k_B, const.mu_B
N = 30
ROW = np.sqrt(3) / 2


class DipolarAndAnisotropy(Energy):
    """
    The terms of the paper that Fidimag does not have: a dipolar field cut at 10
    sites in a periodic hexagonal lattice, and the anisotropy as the field
    2 K <m_z> (the driver refuses the single-ion one, which is not a field)
    """

    def __init__(self, tensor, K):
        self.tensor, self.K, self.name, self.jac = tensor, K, 'DipolarAndAnisotropy', True

    def compute_field(self, t=0, spin=None):
        m = self.spin if spin is None else spin
        self.field[:] = self.tensor @ m
        self.field[2::3] += 2 * self.K * m[2::3]
        self.field *= kB / MU
        self.energy[:] = -0.5 * MU * (self.field * m).reshape(-1, 3).sum(axis=1)
        return self.field


def fe3gete2(h, K, J=0.7, D=0.2, Jdip=0.35):
    # The periodic cell of the paper is a rectangle, with every second row shifted by half a site
    j, i = np.divmod(np.arange(N * N), N)
    x = np.stack([i + 0.5 * (j % 2), ROW * j, 0 * i], axis=1)
    cell = np.array([N, ROW * N, 1])
    r = x[None] - x[:, None]
    r -= cell * np.rint(r / cell)
    d = np.linalg.norm(r, axis=-1)
    np.fill_diagonal(d, np.inf)

    mesh = HexagonalMesh(0.5, N, N, periodicity=(True, True))
    mesh.coordinates = x
    bonds = [(1, 0, 0), (-1, 0, 0), (0.5, ROW, 0), (-0.5, -ROW, 0), (-0.5, ROW, 0), (0.5, -ROW, 0)]
    mesh.neighbours = np.stack([np.linalg.norm(r - b, axis=-1).argmin(axis=1)
                                for b in bonds], axis=1).astype(np.int32)

    d3 = d[..., None, None]
    tensor = Jdip * (3 * r[..., None] * r[..., None, :] / d3 ** 5 - np.eye(3) / d3 ** 3)
    tensor[d > 10.001] = 0
    tensor = csr_array(tensor.transpose(0, 2, 1, 3).reshape(3 * N * N, -1))

    sim = Sim(mesh, name='cmf_fe3gete2', driver='cmf')
    sim.set_mu_s(MU)
    sim.add(Exchange(J * kB))
    sim.add(DMI(D * kB, dmi_type='interfacial'))
    sim.add(DipolarAndAnisotropy(tensor, K))
    sim.add(Zeeman((0, 0, h * kB / MU)))
    return sim


def skyrmion_number(m, neighbours):
    m = m / np.linalg.norm(m, axis=1)[:, None]
    q = 0
    for a, b in ((0, 2), (2, 4)):
        u, v = m[neighbours[:, a]], m[neighbours[:, b]]
        q += np.arctan2((m * np.cross(u, v)).sum(axis=1),
                        1 + (m * u + u * v + v * m).sum(axis=1)).sum() / (2 * np.pi)
    return q


@pytest.fixture
def published():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cmf_fe3gete2.npz')
    with np.load(path) as data:
        before, m = data['m'].astype(float)
        return before, m, fe3gete2(data['h'][1], data['K'].astype(float))


def test_the_published_state_solves_the_mean_field_equations(published):
    # An error of 1% in J or K, or of 2% in the dipolar term, gives more than 9e-4
    _, m, sim = published
    sim.set_m(m.ravel(), normalise=False)
    sim.driver.iterate(T=2)
    assert np.sqrt(np.mean(sim.driver.resid ** 2)) < 4e-4


@pytest.mark.slow
def test_a_field_step_gives_the_published_skyrmions(published):
    before, m_paper, sim = published
    assert np.abs(before - m_paper).max() > 0.4

    sim.set_m(before.ravel(), normalise=False)
    assert sim.driver.minimise(T=2, stopping_dm=1e-5, mixing=1).converged

    m = sim.spin.reshape(-1, 3)
    assert np.abs(m - m_paper).max() < 0.03
    assert m[:, 2].mean() == pytest.approx(m_paper[:, 2].mean(), abs=5e-4)
    assert skyrmion_number(m, sim.mesh.neighbours) == pytest.approx(-13, abs=1e-6)
