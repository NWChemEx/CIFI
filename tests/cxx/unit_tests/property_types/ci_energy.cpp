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

#include "test_property_types.hpp"
#include <cifi/property_types/ci_energy.hpp>

using namespace cifi::property_types;

TEST_CASE("CIEnergy") {
    test_cifi::test_property_type<ci_energy>({"Hamiltonian", "Reference"},
                                             {"Energy"});
}
