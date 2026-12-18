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

using pt    = simde::MOERI4;
using ao_pt = simde::ERI4;

using tensorwrapper::operations::approximately_equal;

using mos_squared = simde::type::mos_squared;
using braket_type =
  simde::type::braket<mos_squared, simde::type::v_ee_type, mos_squared>;

namespace {

/** @brief Runs "MO ERI4" with made up data.
 *
 *  The AO ERIs are of type @p AOType and the MO coefficients of type
 *  @p MOType.
 *
 *  @return The MO ERIs and their correct values.
 */
template<typename AOType, typename MOType>
auto run_eri4(pluginplay::Module& mod) {
    // Non-symmetric data, and different MOs for each index, so that a
    // permuted index is caught
    std::vector<double> eri_ao(16);
    for(std::size_t i = 0; i < 16; ++i) eri_ao[i] = 0.1 * (i + 1);
    const std::vector<std::vector<double>> cs{{1.0, 0.5, -1.0, 2.0},
                                              {0.0, 1.0, 1.0, 3.0},
                                              {2.0, 0.0, 1.0, -1.0},
                                              {1.0, 1.0, 0.5, 0.0}};

    const auto aos = test_cifi::h2_aos();
    std::vector<simde::type::mos> mos;
    for(const auto& c : cs)
        mos.emplace_back(aos, test_cifi::make_tensor<MOType>({2, 2}, c));

    auto ao_ints = pluginplay::make_lambda<ao_pt>([=](const auto& braket) {
        simde::type::aos_squared aos2(aos, aos);
        REQUIRE(braket.bra() == aos2);
        REQUIRE(braket.ket() == aos2);
        return test_cifi::make_tensor<AOType>({2, 2, 2, 2}, eri_ao);
    });
    mod.change_submod("AO ERI4", ao_ints);

    mos_squared bra(mos[0], mos[1]);
    mos_squared ket(mos[2], mos[3]);
    const auto eri_mo =
      mod.run_as<pt>(braket_type(bra, simde::type::v_ee_type{}, ket));

    // (pq|rs) = sum C0(m, p) C1(n, q) (mn|lt) C2(l, r) C3(t, s)
    auto idx = [](std::size_t i, std::size_t j, std::size_t k, std::size_t l) {
        return ((i * 2 + j) * 2 + k) * 2 + l;
    };
    std::vector<double> corr(16, 0.0);
    for(std::size_t p = 0; p < 2; ++p)
        for(std::size_t q = 0; q < 2; ++q)
            for(std::size_t r = 0; r < 2; ++r)
                for(std::size_t s = 0; s < 2; ++s)
                    for(std::size_t m = 0; m < 2; ++m)
                        for(std::size_t n = 0; n < 2; ++n)
                            for(std::size_t l = 0; l < 2; ++l)
                                for(std::size_t t = 0; t < 2; ++t)
                                    corr[idx(p, q, r, s)] +=
                                      cs[0][m * 2 + p] * cs[1][n * 2 + q] *
                                      eri_ao[idx(m, n, l, t)] *
                                      cs[2][l * 2 + r] * cs[3][t * 2 + s];
    return std::make_pair(eri_mo, corr);
}

} // namespace

TEMPLATE_LIST_TEST_CASE("MOERI4", "", test_cifi::float_types) {
    using float_type = TestType;
    pluginplay::ModuleManager mm;
    mm.load_plugin<cifi::CIFI>();
    auto& mod = mm.at("MO ERI4");

    // The ERIs are sums of many terms, so float loses more precision
    const double tol = 10.0 * test_cifi::tolerance<float_type>();
    auto check       = [&](const auto& result) {
        const auto& [eri_mo, corr] = result;
        REQUIRE(tensorwrapper::utilities::holds_type<float_type>(eri_mo));
        auto corr_t = test_cifi::make_tensor<float_type>({2, 2, 2, 2}, corr);
        REQUIRE(approximately_equal(eri_mo, corr_t, tol));
    };

    SECTION("Same types") { check(run_eri4<float_type, float_type>(mod)); }

    SECTION("Double AO ERIs are converted") {
        check(run_eri4<double, float_type>(mod));
    }

    SECTION("Double MOs are converted") {
        check(run_eri4<float_type, double>(mod));
    }
}

#ifdef ENABLE_SIGMA
TEST_CASE("MOERI4 with incompatible types") {
    pluginplay::ModuleManager mm;
    mm.load_plugin<cifi::CIFI>();
    auto& mod = mm.at("MO ERI4");

    // Only doubles are converted to another type
    using tensorwrapper::types::idouble;
    using tensorwrapper::types::udouble;
    REQUIRE_THROWS(run_eri4<idouble, udouble>(mod));
}
#endif
