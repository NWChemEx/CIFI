/*
 * Copyright 2026 NWChemEx-Project
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 * http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

#include <cifi/cifi.hpp>
#include <pluginplay/plugin/plugin.hpp>
#include <pybind11/pybind11.h>

namespace cifi {

EXPORT_PLUGIN(cifi, CIFI, m) {
    // Only the property types whose inputs and results have Python bindings
    // are exported. DeterminantSpace has none (yet), so ci_space and
    // ci_hamiltonian are C++ only.
    using namespace cifi::property_types;
    EXPORT_PROPERTY_TYPE(ci_energy, m);
}

} // namespace cifi
