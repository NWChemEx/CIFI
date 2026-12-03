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
#include <cifi/determinant_space.hpp>
#include <pluginplay/pluginplay.hpp>
#include <simde/types.hpp>

namespace cifi::property_types {

/** @brief Builds the determinant space of a CI calculation from a reference
 *         wavefunction.
 *
 *  Modules satisfying this property type define the truncation of a CI
 *  calculation, *e.g.*, CISD includes the reference and all of its single and
 *  double excitations. The orbitals of the returned space are those of the
 *  reference.
 *
 *  @tparam ReferenceType The type of the reference wavefunction, *e.g.*,
 *                        simde::type::rscf_wf for a restricted SCF reference.
 */
template<typename ReferenceType>
DECLARE_TEMPLATED_PROPERTY_TYPE(CISpace, ReferenceType);

template<typename ReferenceType>
TEMPLATED_PROPERTY_TYPE_INPUTS(CISpace, ReferenceType) {
    using reference_type = const ReferenceType&;
    auto rv = pluginplay::declare_input().template add_field<reference_type>(
      "Reference");
    rv["Reference"].set_description(
      "The wavefunction the determinants are excitations of");
    return rv;
}

template<typename ReferenceType>
TEMPLATED_PROPERTY_TYPE_RESULTS(CISpace, ReferenceType) {
    auto rv = pluginplay::declare_result().add_field<DeterminantSpace>(
      "Determinant space");
    rv["Determinant space"].set_description(
      "The determinants of the CI expansion and their orbitals");
    return rv;
}

/// Property type for determinant spaces built from a restricted SCF reference
using ci_space = CISpace<simde::type::rscf_wf>;

} // namespace cifi::property_types
