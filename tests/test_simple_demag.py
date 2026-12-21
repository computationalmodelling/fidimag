import numpy as np
import pytest

from fidimag.common import CuboidMesh
from fidimag.common.constant import mu_0
from fidimag.micro import Sim, SimpleDemag


def test_simple_demag():
    """H = -N M in every cell, for a state and an Ms that change between cells."""
    sim = Sim(CuboidMesh(nx=3, ny=2, nz=1, unit_length=1e-9))
    sim.set_Ms(lambda r: 1e5 * r[0])
    sim.set_m(lambda r: (r[0], r[1], 1))
    demag = SimpleDemag(Nx=0.1, Ny=0.3, Nz=0.6)
    sim.add(demag)

    m, Ms = sim.spin.reshape(-1, 3), sim.Ms[:, None]
    N = np.array([0.1, 0.3, 0.6])
    assert np.allclose(demag.compute_field().reshape(-1, 3), -N * m * Ms)
    assert demag.compute_energy() == pytest.approx(0.5 * mu_0 * np.sum(N * (m * Ms) ** 2) * 1e-27)
