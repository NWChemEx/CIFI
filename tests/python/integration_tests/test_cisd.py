# Copyright 2026 NWChemEx-Project
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
# http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

import unittest

import chemcache
import chemist
import cifi
import integrals
import numpy as np
import nux
import parallelzone as pz
import pluginplay as pp
import scf
import simde


class TestCISD(unittest.TestCase):
    def test_cisd(self):
        H = self.mm.run_as(
            simde.HamiltonianFromChemicalSystem(),
            "Born-Oppenheimer approximation",
            self.sys,
        )
        H_e = H.electronic_hamiltonian()
        aos = chemist.wavefunction.AOs(self.aos)
        _, psi = self.mm.run_as(simde.restricted_scf(), "SCF Driver", H_e, aos)

        pt = simde.restricted_correlated_energy()
        egy = self.mm.run_as(pt, "CISD", H_e, psi)
        # The electronic energy. With the nuclear repulsion,
        # 8.002366974166195, the total energy is -75.0112232204171
        self.assertAlmostEqual(np.array(egy), -83.0135901945833, places=6)

    def setUp(self):
        # Setup Module Manager
        self.mm = pp.ModuleManager(pz.runtime.RuntimeView())
        self.mm.load_plugin(cifi.CIFI())
        self.mm.load_plugin(scf.SCF())
        self.mm.load_plugin(integrals.Integrals())
        self.mm.load_plugin(chemcache.ChemCache())
        self.mm.load_plugin(nux.NUX())
        self.mm.wire_defaults()

        # Converge the reference tightly, so the CI energy is reproducible
        for key in ["energy", "density", "gradient"]:
            self.mm.change_input("Loop", key + " tolerance", 1.0e-8)

        # Inputs
        mol = simde.MoleculeFromString()
        basis_set = simde.MolecularBasisSet()
        water = self.mm.at("NWX Molecules").run_as(mol, "water")
        self.aos = self.mm.at("sto-3g").run_as(basis_set, water)
        self.sys = chemist.ChemicalSystem(water)
