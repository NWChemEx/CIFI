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

using pt    = simde::mos_op_base_mos;
using ao_pt = simde::aos_op_base_aos;

using tensorwrapper::operations::approximately_equal;

using braket_type =
  simde::type::braket<simde::type::mos, simde::type::op_base_type,
                      simde::type::mos>;

namespace {

/** @brief Runs "MO integral driver" with made up data.
 *
 *  The AO integrals are of type @p AOType and the MO coefficients of type
 *  @p MOType.
 *
 *  @return The MO integrals and their correct values.
 */
template<typename AOType, typename MOType>
auto run_driver(pluginplay::Module& mod) {
    // Non-symmetric data, so that a transposed index is caught
    const std::vector<double> o_ao{1.0, 2.0, 3.0, 4.0};
    const std::vector<double> c_bra{1.0, 0.5, -1.0, 2.0};
    const std::vector<double> c_ket{0.0, 1.0, 1.0, 3.0};

    const auto aos = test_cifi::h2_aos();
    simde::type::mos bra(aos, test_cifi::make_tensor<MOType>({2, 2}, c_bra));
    simde::type::mos ket(aos, test_cifi::make_tensor<MOType>({2, 2}, c_ket));
    simde::type::t_e_type t_e(simde::type::electron{});

    auto ao_ints = pluginplay::make_lambda<ao_pt>([=](const auto& braket) {
        // The AO integrals are requested for the operator in the AOs
        REQUIRE(braket.bra() == aos);
        REQUIRE(braket.ket() == aos);
        REQUIRE(braket.op().are_equal(t_e));
        return test_cifi::make_tensor<AOType>({2, 2}, o_ao);
    });
    mod.change_submod("AO integrals", ao_ints);

    const auto o_mo = mod.run_as<pt>(braket_type(bra, t_e, ket));

    // O_pq = sum_mn C_bra(m, p) O(m, n) C_ket(n, q)
    std::vector<double> corr(4, 0.0);
    for(std::size_t p = 0; p < 2; ++p)
        for(std::size_t q = 0; q < 2; ++q)
            for(std::size_t m = 0; m < 2; ++m)
                for(std::size_t n = 0; n < 2; ++n)
                    corr[p * 2 + q] +=
                      c_bra[m * 2 + p] * o_ao[m * 2 + n] * c_ket[n * 2 + q];
    return std::make_pair(o_mo, corr);
}

} // namespace

TEMPLATE_LIST_TEST_CASE("MOIntegralDriver", "", test_cifi::float_types) {
    using float_type = TestType;
    pluginplay::ModuleManager mm;
    mm.load_plugin<cifi::CIFI>();
    auto& mod = mm.at("MO integral driver");

    const double tol = test_cifi::tolerance<float_type>();
    auto check       = [&](const auto& result) {
        const auto& [o_mo, corr] = result;
        REQUIRE(tensorwrapper::utilities::holds_type<float_type>(o_mo));
        auto corr_t = test_cifi::make_tensor<float_type>({2, 2}, corr);
        REQUIRE(approximately_equal(o_mo, corr_t, tol));
    };

    SECTION("Same types") { check(run_driver<float_type, float_type>(mod)); }

    SECTION("Double AO integrals are converted") {
        check(run_driver<double, float_type>(mod));
    }

    SECTION("Double MOs are converted") {
        check(run_driver<float_type, double>(mod));
    }
}

#ifdef ENABLE_SIGMA
TEST_CASE("MOIntegralDriver with incompatible types") {
    pluginplay::ModuleManager mm;
    mm.load_plugin<cifi::CIFI>();
    auto& mod = mm.at("MO integral driver");

    // Only doubles are converted to another type
    using tensorwrapper::types::idouble;
    using tensorwrapper::types::udouble;
    REQUIRE_THROWS(run_driver<idouble, udouble>(mod));
}
#endif
