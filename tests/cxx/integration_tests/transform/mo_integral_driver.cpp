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

using pt = cifi::property_types::mos_op_base_mos;
using Catch::Matchers::WithinAbs;

using braket_type =
  simde::type::braket<simde::type::mos, simde::type::op_base_type,
                      simde::type::mos>;

TEST_CASE("MOIntegralDriver") {
    auto mm        = test_cifi::load_modules();
    const auto mos = test_cifi::h2_mos();
    const auto h2  = test_cifi::make_h2<simde::type::nuclei>();
    simde::type::electron e;

    auto element = [](const simde::type::tensor& t, std::size_t p,
                      std::size_t q) {
        return wtf::cast::cast<double>(t.get_element({p, q}));
    };

    SECTION("Kinetic energy") {
        simde::type::t_e_type t_e(e);
        const auto T =
          mm.run_as<pt>("MO integral driver", braket_type(mos, t_e, mos));

        // Agrees with SCF's DeterminantDriver test for the same orbitals
        REQUIRE_THAT(element(T, 0, 0), WithinAbs(0.637692, 1E-6));

        // The MOs are of different symmetry, so they do not couple
        REQUIRE(std::fabs(element(T, 0, 1)) < 1E-12);
        REQUIRE(std::fabs(element(T, 1, 0)) < 1E-12);
    }

    SECTION("Electron-nuclear attraction") {
        simde::type::v_en_type v_en(e, h2);
        const auto V =
          mm.run_as<pt>("MO integral driver", braket_type(mos, v_en, mos));

        // Agrees with SCF's DeterminantDriver test for the same orbitals
        REQUIRE_THAT(element(V, 0, 0), WithinAbs(-1.96830777255516853, 1E-6));
        REQUIRE(std::fabs(element(V, 0, 1)) < 1E-12);
        REQUIRE(std::fabs(element(V, 1, 0)) < 1E-12);
    }
}
