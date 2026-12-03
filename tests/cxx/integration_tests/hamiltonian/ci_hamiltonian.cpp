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

#include "../integration_tests.hpp"
#include <cmath>

using pt       = cifi::property_types::ci_hamiltonian;
using space_pt = cifi::property_types::ci_space;
using Catch::Matchers::WithinAbs;

using braket_type = simde::type::braket<cifi::DeterminantSpace,
                                        simde::type::electronic_hamiltonian,
                                        cifi::DeterminantSpace>;

TEST_CASE("CIHamiltonian") {
    auto mm = test_cifi::load_modules();
    const auto ref =
      test_cifi::scf_reference(mm, test_cifi::water(mm), "sto-3g");
    const auto space = mm.run_as<space_pt>("CISD space", ref.psi);
    const auto H_CI =
      mm.run_as<pt>("CI Hamiltonian", braket_type(space, ref.H, space));

    auto H = [&](std::size_t i, std::size_t j) {
        return wtf::cast::cast<double>(H_CI.get_element({i, j}));
    };

    // 5 occupied and 2 virtual orbitals: 1 + 20 singles + 120 doubles
    const std::size_t n = 141;
    REQUIRE(space.size() == n);
    REQUIRE(H_CI.logical_layout().shape().as_smooth().extent(0) == n);
    REQUIRE(H_CI.logical_layout().shape().as_smooth().extent(1) == n);

    SECTION("Is symmetric") {
        for(std::size_t i = 0; i < n; ++i)
            for(std::size_t j = i + 1; j < n; ++j) REQUIRE(H(i, j) == H(j, i));
    }

    SECTION("The reference's energy is the SCF energy") {
        REQUIRE_THAT(H(0, 0), WithinAbs(ref.e_scf, 1E-10));
    }

    SECTION("Brillouin's theorem") {
        // The reference is a converged canonical SCF, so it does not mix with
        // the single excitations
        for(std::size_t i = 1; i <= 20; ++i) REQUIRE(std::fabs(H(0, i)) < 1E-6);
    }

    SECTION("Spot check selected elements") {
        REQUIRE_THAT(H(1, 1), WithinAbs(-62.9597464346487854, 1E-12));
        REQUIRE_THAT(H(3, 1), WithinAbs(0.0172405392927636, 1E-12));
        REQUIRE_THAT(H(5, 2), WithinAbs(-0.0046225003078829, 1E-12));
    }
}
