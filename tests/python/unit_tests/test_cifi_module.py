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

import cifi
import parallelzone as pz
import pluginplay as pp


class TestCIFIModule(unittest.TestCase):
    def test_plugin(self):
        mm = pp.ModuleManager(pz.runtime.RuntimeView())
        mm.load_plugin(cifi.CIFI())
        for key in [
            "CISD",
            "CISD space",
            "CI Hamiltonian",
            "MO integral driver",
            "MO ERI4",
        ]:
            self.assertEqual(mm.count(key), 1)

    def test_ci_energy(self):
        # The property type is exported, so Python can run CI-FI modules
        self.assertIsNotNone(cifi.ci_energy())
