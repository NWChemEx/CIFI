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
#include <pluginplay/pluginplay.hpp>
#include <simde/types.hpp>

namespace cifi::property_types {

/** @brief Computes the CI energy of an electronic Hamiltonian, expanding the
 *         CI wavefunction about a reference wavefunction.
 *
 *  Modules satisfying this property type build a space of determinants from
 *  the reference, *e.g.*, all single and double excitations of it, and return
 *  the lowest eigenvalue of the electronic Hamiltonian in that space.
 *
 *  The Hamiltonian is the electronic Hamiltonian, so the energy is the
 *  electronic energy, *i.e.*, it includes the energy of the reference but not
 *  the nuclear-nuclear repulsion. The inputs mirror those of
 *  scf::property_types::SCF, with the AOs replaced by the reference whose
 *  orbitals the CI is expanded in.
 *
 *  @tparam ReferenceType The type of the reference wavefunction, *e.g.*,
 *                        simde::type::rscf_wf for a restricted SCF reference.
 */
template<typename ReferenceType>
DECLARE_TEMPLATED_PROPERTY_TYPE(CIEnergy, ReferenceType);

template<typename ReferenceType>
TEMPLATED_PROPERTY_TYPE_INPUTS(CIEnergy, ReferenceType) {
    using hamiltonian_type = const simde::type::electronic_hamiltonian&;
    using reference_type   = const ReferenceType&;
    auto rv                = pluginplay::declare_input()
                .template add_field<hamiltonian_type>("Hamiltonian")
                .template add_field<reference_type>("Reference");
    rv["Hamiltonian"].set_description(
      "The electronic Hamiltonian of the system");
    rv["Reference"].set_description(
      "The wavefunction the CI wavefunction is expanded about");
    return rv;
}

template<typename ReferenceType>
TEMPLATED_PROPERTY_TYPE_RESULTS(CIEnergy, ReferenceType) {
    auto rv =
      pluginplay::declare_result().add_field<simde::type::tensor>("Energy");
    rv["Energy"].set_description("The electronic energy of the lowest root");
    return rv;
}

/// Property type for CI about a restricted SCF reference
using ci_energy = CIEnergy<simde::type::rscf_wf>;

} // namespace cifi::property_types
