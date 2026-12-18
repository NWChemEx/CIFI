.. Copyright 2026 NWChemEx-Project
..
.. Licensed under the Apache License, Version 2.0 (the "License");
.. you may not use this file except in compliance with the License.
.. You may obtain a copy of the License at
..
.. http://www.apache.org/licenses/LICENSE-2.0
..
.. Unless required by applicable law or agreed to in writing, software
.. distributed under the License is distributed on an "AS IS" BASIS,
.. WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
.. See the License for the specific language governing permissions and
.. limitations under the License.

.. _cifi_architecture:

##########################
Designing the CI-FI Plugin
##########################

This page describes how CI-FI splits configuration interaction (CI)
calculations into modules, and why.

***********
What is CI?
***********

A CI wavefunction is a linear combination of Slater determinants,

.. math::

   \Psi = \sum_I c_I \Phi_I,

where the determinants :math:`\Phi_I` are built from a fixed set of orbitals,
usually those of an SCF calculation. The coefficients :math:`c_I` and the
energy are the lowest eigenvector and eigenvalue of the CI Hamiltonian,
:math:`H_{IJ} = \langle \Phi_I | \hat{H} | \Phi_J \rangle`. Which
determinants are included sets the truncation of the CI. For example, CISD
includes the reference determinant and all determinants obtained from it by
moving one (singles) or two (doubles) electrons from occupied to virtual
orbitals.

**************
Considerations
**************

Reuse SimDE
   Steps which SimDE already has a property type for, *e.g.*, evaluating an
   operator in a basis (``simde::EvaluateBraKet``) or diagonalizing a matrix
   (``simde::EigenSolve``), should use it, so CI-FI composes with modules from
   other plugins.

No dependency on other plugins
   CI-FI needs AO integrals (Integrals), an eigensolver (SCF), and a reference
   wavefunction (SCF), but SCF and Integrals should not become link-time
   dependencies of CI-FI. SCF solves the same problem for the modules it needs
   from NUX, Integrals, and ChemCache by recording default submodules by
   plugin name.

Swappable steps
   The truncation, the integral evaluation, and the eigensolver are the
   steps most likely to change, so each should be a submodule.

The reference is an input
   SCF's ``Many-Body Driver`` is expected to gain steps which compute a
   correlated energy from the converged SCF wavefunction. A CI module which
   takes the reference wavefunction, rather than running the SCF itself, can
   be one of those steps.

Testability
   Each module should be testable without the others, *e.g.*, the CI
   Hamiltonian from made-up MO integrals.

********
Strategy
********

Modules
=======

The modules, the property types they satisfy, and their default submodules
are:

.. list-table::
   :header-rows: 1
   :widths: 22 33 45

   * - Module
     - Property type
     - Submodules (default)
   * - ``CISD``
     - ``simde::restricted_correlated_energy``
     - ``Determinant space`` (``CISD space``), ``CI Hamiltonian``
       (``CI Hamiltonian``), ``Eigensolver`` (SCF's ``Eigen Solve``)
   * - ``CISD space``
     - ``cifi::property_types::ci_space``
     - None
   * - ``CI Hamiltonian``
     - ``cifi::property_types::ci_hamiltonian``
     - ``One-electron integrals`` (``MO integral driver``),
       ``Two-electron integrals`` (``MO ERI4``)
   * - ``MO integral driver``
     - ``simde::mos_op_base_mos``
     - ``AO integrals`` (Integrals' ``AO integral driver``)
   * - ``MO ERI4``
     - ``simde::MOERI4``
     - ``AO ERI4`` (Integrals' ``ERI4``)

``CISD`` is the entry point. Given the electronic Hamiltonian and an SCF
wavefunction, it asks ``Determinant space`` for the determinants, asks
``CI Hamiltonian`` for :math:`H_{IJ}` in those determinants, diagonalizes it
with ``Eigensolver``, and returns the lowest eigenvalue, *i.e.*, the first
(see :ref:`ci_floating_point_types`). Like the energy of
SCF's ``SCF Driver``, the energy is electronic, *i.e.*, it does not include
the nuclear-nuclear repulsion. Another truncation is another module
satisfying ``ci_space`` used as ``Determinant space``.

The defaults from Integrals and SCF are recorded with ``default_submod_from``
and set by ``ModuleManager::wire_defaults`` when those plugins are loaded. If
they are not loaded the submodules are left unset, and CI-FI never links against
them.

Property types
==============

CI-FI defines the two property types which name its ``DeterminantSpace``
class, ``ci_space`` and ``ci_hamiltonian``. The others are SimDE's.

``restricted_correlated_energy``
(``simde::CorrelatedEnergy<simde::type::rscf_wf>``) takes the electronic
Hamiltonian and the reference wavefunction and returns the energy. Its inputs
mirror those of ``simde::restricted_scf``, with the AOs replaced by the
reference. It is not specific to CI: any correlated method expanded about an
SCF reference, *e.g.*, MP2 or CC, can satisfy it. ``ci_space``
(``cifi::property_types::CISpace<simde::type::rscf_wf>``) takes the reference
and returns a ``cifi::DeterminantSpace``. Both are templated on the type of
the reference, like ``simde::SCF``.

The other three are ``simde::EvaluateBraKet`` property types:

- ``mos_op_base_mos`` is :math:`\langle p | \hat{o} | q \rangle` for a
  one-electron operator :math:`\hat{o}` and MOs :math:`p` and :math:`q`.
- ``MOERI4`` is :math:`(pq|rs)`, with bra and ket
  ``simde::type::mos_squared``, the MO analog of ``simde::type::aos_squared``.
- ``ci_hamiltonian`` is :math:`\langle \Phi_I | \hat{H} | \Phi_J \rangle`
  with ``cifi::DeterminantSpace`` as the bra and ket. This is why
  ``DeterminantSpace`` derives from ``chemist::wavefunction::VectorSpace``:
  the CI Hamiltonian is then the tensor representation of the electronic
  Hamiltonian in a space, exactly as the AO Fock matrix is the tensor
  representation of the Fock operator in the AOs.

Classes
=======

``cifi::OccupationString`` is a determinant in the occupation number
representation: one bit string per spin, with bit :math:`p` set when spatial
orbital :math:`p` is occupied by an electron of that spin. It knows how many
orbitals there are but not what they are. ``cifi::DeterminantSpace`` pairs an
ordered list of determinants with the MOs they are built from. The CISD space
keeps the MOs of the reference, but not its orbital energies, as
``simde::type::mos``.

Slater-Condon rules
===================

``CI Hamiltonian`` decomposes the electronic Hamiltonian into its terms,
honoring their coefficients. The kinetic energy and electron-nuclear
attraction are evaluated with ``One-electron integrals`` and summed into
:math:`h_{pq}`, and the electron-electron repulsion with
``Two-electron integrals``. Any other term is an error. Each element of the
CI Hamiltonian is then evaluated with the Slater-Condon rules in spin
orbitals, using
:math:`\langle mn || pq \rangle = (mp|nq) - (mq|np)`, where integrals
between spin orbitals of different spin vanish:

.. math::

   \langle \Phi | \hat{H} | \Phi \rangle =&
      \sum_m h_{mm} + \sum_{m<n} \langle mn || mn \rangle \\
   \langle \Phi | \hat{H} | \Phi_m^p \rangle =&
      \pm\left(h_{mp} + \sum_n \langle mn || pn \rangle\right) \\
   \langle \Phi | \hat{H} | \Phi_{mn}^{pq} \rangle =&
      \pm \langle mn || pq \rangle

Determinants differing by more than two electrons do not interact. The phase
is that of moving the holes to the front of the bra and the particles to the
front of the ket, with the spin orbitals of a determinant ordered
:math:`\alpha` before :math:`\beta`, and by orbital within a spin. The rules
live in the private ``hamiltonian/slater_condon.hpp`` so they can be unit
tested directly.

Determinant order
=================

``CISD space`` orders its determinants as: the reference; the :math:`\alpha`
and then :math:`\beta` singles; the :math:`\alpha\beta`, :math:`\alpha\alpha`,
and :math:`\beta\beta` doubles. The reference is first, so :math:`H_{00}` is
the energy of the reference, *i.e.*, the SCF energy. The original
implementation put the reference last.

.. _ci_floating_point_types:

Floating-point types
====================

The modules work with any of TensorWrapper's floating-point types, *e.g.*,
``double`` or the uncertain types QCUP-SCF uses, and follow SCF's lead in
two places:

- **Mixed types.** Tensors of different floating-point types can not be
  combined, and WTF does not yet convert between them. As in SCF's
  ``Many-Body Driver`` and its XC quadratures, a tensor holding doubles is
  converted to the type of the others, with no uncertainty, and any other
  mix of types is an error. The conversions use the helpers in TensorWrapper's
  ``tensorwrapper/utilities/floating_point_conversion.hpp``, which SCF's XC
  quadratures share. ``MO integral driver`` and ``MO ERI4`` convert
  the AO integrals or the MO coefficients, so, *e.g.*, the doubles of
  Integrals' ``ERI4`` are combined with the uncertain MOs of QCUP-SCF.
  ``CI Hamiltonian`` converts the MO integrals of the terms of the
  Hamiltonian, and builds :math:`H_{IJ}` in their type.
- **The lowest root.** Like SCF, which takes the occupied orbitals to be the
  first ones, ``CISD`` relies on ``Eigensolver`` returning the eigenvalues in
  ascending order and returns the first, in its floating-point type. SCF's
  ``Eigen Solve`` sends ``float`` and ``double`` matrices to Eigen and
  uncertain ones to a Jacobi solver, which orders the eigenvalues by their
  centers. Uncertain eigenvalues may overlap, in which case the lowest root is
  the one with the lowest center.

The Slater-Condon rules are templates, instantiated for each of
TensorWrapper's floating-point types, so each element of :math:`H_{IJ}` is
evaluated in the type of the integrals. With ``udouble`` the dependence of
the elements on the same integrals is tracked. With intervals it is not, and
because every integral contributes to many elements, the interval of the CI
energy is much wider than those of its inputs. For water in STO-3G, the
radius of the QCUP-SCF energy is about :math:`6\times10^{-5}` Hartree while
that of the CISD energy computed from its orbitals is about :math:`0.07`
Hartree.

**********************
Further Considerations
**********************

- The uncertainty of the CI energy is only that propagated from the
  integrals and orbitals. Unlike QCUP-SCF, which attaches the uncertainty of
  its incomplete convergence, CI-FI attaches none of its own, *e.g.*, for the
  convergence of an iterative eigensolver.
- Propagating intervals through the CI overestimates the uncertainty (see
  :ref:`ci_floating_point_types`).
- The CI Hamiltonian is a dense matrix that is fully diagonalized, and the MO
  ERIs are a dense four-index tensor. Both limit CI-FI to small systems. An
  iterative (*e.g.*, Davidson) eigensolver which only needs
  :math:`\mathbf{H}\mathbf{c}` would remove the first limit, and would be
  another module for ``Eigensolver``-like steps.
- Only the lowest root is returned, and the CI coefficients are discarded,
  as Chemist has no CI wavefunction class yet.
- References are restricted (closed shell) and no orbitals are frozen.
- ``DeterminantSpace`` has no Python bindings, so ``ci_space`` and
  ``ci_hamiltonian`` are not exported to Python.
- There is no module computing the total energy of a chemical system with
  CI, the counterpart of SCF's ``Many-Body Driver``. Since
  ``restricted_scf`` and ``restricted_correlated_energy`` are both SimDE
  property types, SCF's ``Many-Body Driver`` can gain a correlation step
  which runs CI, rather than CI-FI duplicating the driver.
