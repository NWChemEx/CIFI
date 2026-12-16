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

#pragma once
#include <cifi/property_types/property_types.hpp>
#include <simde/simde.hpp>

/** @namespace cifi::hamiltonian
 *
 *  @brief Modules which build the Hamiltonian in a space of determinants
 */
namespace cifi::hamiltonian {

DECLARE_MODULE(CIHamiltonian);

inline void load_modules(pluginplay::ModuleMap& modules) {
    modules.add_module<CIHamiltonian>("CI Hamiltonian");
}

inline void set_defaults(pluginplay::ModuleMap& modules) {
    modules.change_submod("CI Hamiltonian", "One-electron integrals",
                          "MO integral driver");
    modules.change_submod("CI Hamiltonian", "Two-electron integrals",
                          "MO ERI4");
}

} // namespace cifi::hamiltonian
