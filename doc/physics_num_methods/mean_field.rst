Classical mean-field model
==========================

The mean-field model gives the average of every spin of a lattice at a
temperature :math:`T`, without the fluctuations of the Monte Carlo method or of
the stochastic LLG equation. It is a cheap way to explore the phases of a system,
and the length of the average spins can be different at every site, for example
in the wall of a domain. The method is the one of Hovorka and Sluckin [1]_, and it
was used to study the domains and skyrmions of Fe\ :sub:`3`\ GeTe\ :sub:`2` [2]_.

Every spin :math:`\vec{S}_i`, of unit length and moment :math:`\mu_s`, is in the
effective field of the average of the others. The average
:math:`\vec{m}_i=\langle\vec{S}_i\rangle` of a classical spin in a field is

.. math::
   \vec{m}_i = L(x_i) \frac{\vec{B}_i}{|\vec{B}_i|}, \qquad
   x_i = \frac{\mu_s |\vec{B}_i|}{k_B T}, \qquad
   L(x) = \coth x - \frac{1}{x}

where :math:`L` is the Langevin function, and

.. math::
   \vec{B}_i = - \frac{1}{\mu_s} \frac{\partial \mathcal{H}}{\partial \vec{S}_i}
   \bigg|_{\vec{S}=\vec{m}}

is the field of the interactions of the simulation at the average spins. As
:math:`\vec{B}_i` depends on :math:`\vec{m}`, the equations are solved by
iteration, where :math:`\lambda` is the parameter ``mixing``,

.. math::
   \vec{m}_i \leftarrow \vec{m}_i + \lambda \left[ L(x_i)
   \frac{\vec{B}_i}{|\vec{B}_i|} - \vec{m}_i \right]

In [1]_ the spins are updated one by one, and in Fidimag all at once. The
solutions are the same. For a ferromagnet with exchange :math:`J` and :math:`z`
neighbours, the average spin vanishes above :math:`k_B T_c = z J / 3`, which is
higher than the real critical temperature because the fluctuations are ignored.

The driver is ``cmf``, for the atomistic simulations::

    sim = Sim(mesh, driver='cmf')
    sim.set_mu_s(mu_s)
    sim.add(Exchange(J))
    sim.add(DMI(D, dmi_type='interfacial'))
    sim.add(Zeeman((0, 0, B)))

    sim.set_m((0, 0, 1))
    result = sim.driver.minimise(T=10, mixing=0.5)

To follow a hysteresis curve, change the field or the temperature and call
``minimise`` again, which starts from the last solution. The notebook
:doc:`../user_guide/ipynb/mean-field-chiral-magnet` does this for a chiral magnet,
and compares the states it reaches.

There are a few things to take into account:

* There can be many solutions, and the one that is found depends on the initial
  state. To compare two of them, the quantity that matters is the free energy and
  not the energy, which is the one in ``result.total_energy``. With
  :math:`\vec{B}^{\text{int}}_i` the field without the Zeeman term, it is

  .. math::
     F = - k_B T \sum_i \ln \left( 4 \pi \frac{\sinh x_i}{x_i} \right)
         + \frac{1}{2} \sum_i \mu_s \vec{m}_i \cdot \vec{B}^{\text{int}}_i

* A single-ion anisotropy is refused, since the average of a spin in it is not
  along its effective field. In [2]_ it is approximated by the field
  :math:`(2 K / \mu_s) \langle S_z \rangle \hat{z}`, which contributes to the order
  of the spins even if they do not interact. ``tests/test_cmf_fe3gete2.py``
  does this with an interaction of its own, to compare with the data of [2]_.

* The iteration can be slow close to :math:`T_c`, where the Anderson mixing
  (``history=8``) helps, and for skyrmions or stripes, where the Anderson mixing
  can stall and ``history=0`` is safer.

.. [1] O. Hovorka and T. J. Sluckin, *A computational mean-field model of interacting
   non-collinear classical spins*, `arXiv:2007.12777 <https://arxiv.org/abs/2007.12777>`_ (2020).

.. [2] M. T. Birch et al., *History-dependent domain and skyrmion formation in 2D van der
   Waals magnet Fe3GeTe2*, `Nat. Commun. 13, 3035 <https://doi.org/10.1038/s41467-022-30740-7>`_ (2022).
