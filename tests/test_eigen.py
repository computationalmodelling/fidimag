import numpy as np
import pytest

from fidimag.atomistic.eigen import EigenProblem
from fidimag.common import CuboidMesh

N, J, D, H = 6, 1.0, 0.3, 0.9


@pytest.mark.parametrize('axis', [0, 1, 2])
@pytest.mark.parametrize('periodic', [True, False])
def test_spin_waves_of_a_chain(axis, periodic):
    """Uniform state along the chain, in a field: w = H + 2 J (1 - cos q) + 2 D sin q.

    The D term is there only if periodic: with free ends it changes the phase
    of the waves and shifts the exchange, so the test leaves D out.
    """
    shape, pbc, u = [1, 1, 1], [False] * 3, np.zeros(3)
    shape[axis], pbc[axis], u[axis] = N, periodic, 1
    mesh = CuboidMesh(nx=shape[0], ny=shape[1], nz=shape[2], periodicity=tuple(pbc))
    d = D if periodic else 0
    w, _ = EigenProblem(mesh, np.tile(u, N), J=J, D=d, H=H * u).solve_dense()

    q = np.pi * np.arange(N) / N * (2 if periodic else 1)
    assert np.allclose(np.sort(w), np.sort(H + 2 * J * (1 - np.cos(q)) + 2 * d * np.sin(q)))
