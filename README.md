<!--
  ~ Copyright 2026 NWChemEx-Project
  ~
  ~ Licensed under the Apache License, Version 2.0 (the "License");
  ~ you may not use this file except in compliance with the License.
  ~ You may obtain a copy of the License at
  ~
  ~ http://www.apache.org/licenses/LICENSE-2.0
  ~
  ~ Unless required by applicable law or agreed to in writing, software
  ~ distributed under the License is distributed on an "AS IS" BASIS,
  ~ WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
  ~ See the License for the specific language governing permissions and
  ~ limitations under the License.
-->

# Configuration Interaction Framework and Infrastructure (CI-FI)

[![Nightly Workflow](https://github.com/NWChemEx/CIFI/actions/workflows/nightly.yaml/badge.svg)](https://github.com/NWChemEx/CIFI/actions/workflows/nightly.yaml)

Configuration interaction (CI) methods for the NWChemEx ecosystem. The CI-FI
plugin's `CISD` module computes the CISD electronic energy of an electronic
Hamiltonian, expanded about a restricted SCF reference wavefunction:

```c++
pluginplay::ModuleManager mm;
mm.load_plugin<cifi::CIFI>();
mm.load_plugin<scf::SCF>();               // Eigensolver and SCF reference
mm.load_plugin<integrals::Integrals>();   // AO integrals
mm.wire_defaults();

using pt = simde::restricted_correlated_energy;
auto e   = mm.run_as<pt>("CISD", H_elec, scf_wavefunction);
```

The calculation is split into modules for the determinant space, the CI
Hamiltonian, the AO to MO integral transformations, and the eigensolver, each
of which can be replaced. See the design documentation in `docs/` for details.
