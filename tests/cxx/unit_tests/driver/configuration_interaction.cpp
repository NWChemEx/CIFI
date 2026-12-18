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

#include "../../test_cifi.hpp"

using pt       = simde::restricted_correlated_energy;
using space_pt = cifi::property_types::ci_space;
using ham_pt   = cifi::property_types::ci_hamiltonian;
using eigen_pt = simde::EigenSolve;

using cifi::DeterminantSpace;
using tensorwrapper::operations::approximately_equal;

TEMPLATE_LIST_TEST_CASE("ConfigurationInteraction", "",
                        test_cifi::float_types) {
    using float_type = TestType;
    pluginplay::ModuleManager mm;
    mm.load_plugin<cifi::CIFI>();
    auto& mod = mm.at("CISD");

    const auto H   = test_cifi::h2_hamiltonian();
    const auto psi = test_cifi::h2_wave_function();
    const DeterminantSpace space(test_cifi::h2_mos(),
                                 test_cifi::two_orbital_cisd_determinants());
    const auto H_CI =
      test_cifi::make_tensor<float_type>({2, 2}, {1.0, 2.0, 2.0, 3.0});

    // Each submodule checks it receives what the previous one returned
    auto space_mod = pluginplay::make_lambda<space_pt>([=](const auto& ref) {
        REQUIRE(ref == psi);
        return space;
    });
    auto ham_mod   = pluginplay::make_lambda<ham_pt>([=](const auto& braket) {
        REQUIRE(braket.bra() == space);
        REQUIRE(braket.op() == H);
        REQUIRE(braket.ket() == space);
        return H_CI;
    });
    // Eigensolvers return the eigenvalues in ascending order
    auto eigen_mod = pluginplay::make_lambda<eigen_pt>([=](const auto& A) {
        REQUIRE(approximately_equal(A, H_CI, 1E-14));
        auto values =
          test_cifi::make_tensor<float_type>({4}, {-1.5, -1.0, 0.5, 2.0});
        auto vectors = test_cifi::make_tensor<float_type>({1}, {0.0});
        return std::make_tuple(values, vectors);
    });
    mod.change_submod("Determinant space", space_mod);
    mod.change_submod("CI Hamiltonian", ham_mod);
    mod.change_submod("Eigensolver", eigen_mod);

    // The lowest root, i.e., the first, of the type of the eigenvalues
    const auto e = mod.run_as<pt>(H, psi);
    REQUIRE(tensorwrapper::utilities::holds_type<float_type>(e));
    REQUIRE(approximately_equal(
      e, test_cifi::make_tensor<float_type>({}, {-1.5}), 1E-14));
}
