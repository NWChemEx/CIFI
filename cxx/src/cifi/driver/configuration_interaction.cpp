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

#include "driver.hpp"
#include <stdexcept>
#include <tensorwrapper/utilities/make_tensor.hpp>
#include <vector>

namespace cifi::driver {
namespace {

const auto desc = R"(
Configuration Interaction
-------------------------

Computes the electronic energy of a configuration interaction (CI)
wavefunction expanded about a reference wavefunction. "Determinant space"
builds the determinants of the CI expansion from the reference, "CI
Hamiltonian" builds the tensor representation of the electronic Hamiltonian
in those determinants, and "Eigensolver" diagonalizes it. The result is the
lowest eigenvalue, i.e., the electronic energy of the ground state. It does
not include the nuclear-nuclear repulsion.

As in SCF, "Eigensolver" must return the eigenvalues in ascending order, and
the lowest is the first. For uncertain types, whose values may overlap, the
order is that of the eigensolver, e.g., SCF's "Eigen Solve" orders them by
their centers. The energy has the floating-point type of the CI Hamiltonian,
e.g., double or an uncertain type.

"Determinant space" sets the truncation of the CI. This module is registered
as "CISD", whose "Determinant space" is "CISD space".
)";

} // namespace

using pt       = simde::restricted_correlated_energy;
using space_pt = simde::restricted_ci_space;
using ham_pt   = simde::ci_hamiltonian;
using eigen_pt = simde::EigenSolve;

using ci_braket = simde::type::braket<simde::type::determinant_space,
                                      simde::type::electronic_hamiltonian,
                                      simde::type::determinant_space>;

MODULE_CTOR(ConfigurationInteraction) {
    description(desc);
    satisfies_property_type<pt>();
    add_submodule<space_pt>("Determinant space")
      .set_description("Builds the determinants of the CI expansion");
    add_submodule<ham_pt>("CI Hamiltonian")
      .set_description("Builds the Hamiltonian in the determinant space");
    add_submodule<eigen_pt>("Eigensolver")
      .set_description("Diagonalizes the CI Hamiltonian");
}

MODULE_RUN(ConfigurationInteraction) {
    const auto& [H, psi] = pt::unwrap_inputs(inputs);

    auto& space_mod   = submods.at("Determinant space");
    const auto& space = space_mod.run_as<space_pt>(psi);

    auto& ham_mod    = submods.at("CI Hamiltonian");
    const auto& H_CI = ham_mod.run_as<ham_pt>(ci_braket(space, H, space));

    auto& eigen_mod            = submods.at("Eigensolver");
    const auto& [evals, evecs] = eigen_mod.run_as<eigen_pt>(H_CI);

    // Like SCF, relies on the eigensolver returning the eigenvalues in
    // ascending order, so the lowest root is the first
    using tensorwrapper::buffer::make_contiguous;
    using tensorwrapper::buffer::visit_contiguous_buffer;
    auto lowest_root = [](auto values) {
        if(values.empty()) {
            throw std::runtime_error("The determinant space must not be empty");
        }
        using tensorwrapper::utilities::make_tensor;
        return make_tensor({}, std::vector{values[0]});
    };
    auto e =
      visit_contiguous_buffer(lowest_root, make_contiguous(evals.buffer()));

    auto rv = results();
    return pt::wrap_results(rv, std::move(e));
}

} // namespace cifi::driver
