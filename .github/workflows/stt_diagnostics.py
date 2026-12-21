"""Print the steps of tests/test_stt_dw.py, to compare them with those of Linux.

Run from the folder tests. It is used by macos.yml, for issue #117.
"""
import sys

import numpy as np

from fidimag.common import CuboidMesh
from fidimag.micro import Sim, UniformExchange, UniaxialAnisotropy

sys.path.insert(0, '.')
from test_stt_dw import relax_system  # noqa: E402

mesh = CuboidMesh(nx=1000, ny=1, nz=1, dx=2, dy=2, dz=2.0, unit_length=1e-9)
relax_system(mesh)

sim = Sim(mesh, name='diagnostics', driver='llg_stt')
driver = sim.driver
driver.set_tols(rtol=1e-12, atol=1e-14)
driver.alpha = 0.05
sim.Ms = 8.6e5
sim.set_m(np.load('m0.npy'))
sim.add(UniformExchange(A=1.3e-11))
sim.add(UniaxialAnisotropy(5e4))
driver.jx = -1e12
driver.beta = 1

# One evaluation of the right hand side, against NumPy
m = sim.spin.reshape(-1, 3).copy()
ydot = np.zeros(3 * mesh.n)
driver.sundials_rhs(0, sim.spin, ydot)
h, stt = sim.field.reshape(-1, 3), driver.field_stt.reshape(-1, 3)
gradient = -1e12 * np.gradient(m, 2e-9, axis=0)
a, b, u = 0.05, 1, driver.u0 * driver.p / 8.6e5
hp, tp = (v - np.sum(m * v, axis=1)[:, None] * m for v in (h, gradient))
rhs = (-driver.gamma * (np.cross(m, hp) - a * hp)
       + u * ((1 + a * b) * tp - (b - a) * np.cross(m, tp))) / (1 + a ** 2)
error = np.abs(ydot.reshape(-1, 3) - rhs).max() / np.abs(rhs).max()

print('\nu0 = {!r}, Ms_const = {!r}, gamma = {!r}'.format(driver.u0, driver.Ms_const, driver.gamma))
print('torque field: relative error {:.1e}'.format(np.abs(stt - gradient).max() / np.abs(gradient).max()))
print('dm/dt:        relative error {:.1e}'.format(error))

for t in np.linspace(0, 1e-9, 11):
    driver.run_until(t)
    s = sim.spin.reshape(-1, 3)
    print('t = {:.1e} s: wall at cell {}, <mx> = {:.8f}, max | |m| - 1 | = {:.1e}'.format(
        t, np.argmax(np.hypot(s[:, 1], s[:, 2])), s[:, 0].mean(), sim.compute_spin_error()))
