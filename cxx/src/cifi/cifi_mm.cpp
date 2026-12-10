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

#include "driver/driver.hpp"
#include "hamiltonian/hamiltonian.hpp"
#include "space/space.hpp"
#include "transform/transform.hpp"
#include <cifi/cifi_mm.hpp>

namespace cifi {

PLUGIN_CTOR(CIFI) {
    set_name("cifi");

    // The defaults refer to modules from more than one subdirectory, so all
    // modules are added before any defaults are set
    driver::load_modules(modules());
    hamiltonian::load_modules(modules());
    space::load_modules(modules());
    transform::load_modules(modules());

    driver::set_defaults(modules());
    hamiltonian::set_defaults(modules());

    // Submodules CI-FI does not provide come from these plugins, if loaded
    set_preferred_providers("integrals", "scf");

    default_submod_from("integrals", "MO integral driver", "AO integrals",
                        "AO integral driver");
    default_submod_from("integrals", "MO ERI4", "AO ERI4", "ERI4");

    default_submod_from("scf", "CISD", "Eigensolver", "Eigen Solve");
}

} // namespace cifi
