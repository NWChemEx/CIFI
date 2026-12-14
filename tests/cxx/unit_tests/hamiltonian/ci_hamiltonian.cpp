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

using pt       = simde::ci_hamiltonian;
using one_e_pt = simde::mos_op_base_mos;
using two_e_pt = simde::MOERI4;

using chemist::wavefunction::OccupationString;
using tensorwrapper::operations::approximately_equal;

using braket_type = simde::type::braket<simde::type::determinant_space,
                                        simde::type::electronic_hamiltonian,
                                        simde::type::determinant_space>;

namespace {

/** @brief Replaces the integral submodules of @p mod with made up ones.
 *
 *  The one-electron integrals are of type @p OneEType and the two-electron
 *  integrals of type @p TwoEType. They are only correct for the H2 MOs, and
 *  the operator picks which part of the one-electron integrals is returned.
 */
template<typename OneEType, typename TwoEType>
void set_integrals(pluginplay::Module& mod) {
    test_cifi::TwoOrbitalIntegrals ints;
    const auto mos = test_cifi::h2_mos();

    auto one_e = pluginplay::make_lambda<one_e_pt>([=](const auto& braket) {
        REQUIRE(braket.bra() == mos);
        REQUIRE(braket.ket() == mos);
        const auto* pop = &braket.op();
        if(dynamic_cast<const simde::type::t_e_type*>(pop)) {
            return test_cifi::make_tensor<OneEType>({2, 2}, ints.t());
        }
        REQUIRE(dynamic_cast<const simde::type::v_en_type*>(pop) != nullptr);
        return test_cifi::make_tensor<OneEType>({2, 2}, ints.v());
    });
    auto two_e = pluginplay::make_lambda<two_e_pt>([=](const auto& braket) {
        simde::type::mos_squared mos2(mos, mos);
        REQUIRE(braket.bra() == mos2);
        REQUIRE(braket.ket() == mos2);
        return test_cifi::make_tensor<TwoEType>({2, 2, 2, 2}, ints.eri());
    });
    mod.change_submod("One-electron integrals", one_e);
    mod.change_submod("Two-electron integrals", two_e);
}

} // namespace

TEMPLATE_LIST_TEST_CASE("CIHamiltonian", "", test_cifi::float_types) {
    using float_type = TestType;
    pluginplay::ModuleManager mm;
    mm.load_plugin<cifi::CIFI>();
    auto& mod = mm.at("CI Hamiltonian");

    test_cifi::TwoOrbitalIntegrals ints;
    const auto mos   = test_cifi::h2_mos();
    const auto H     = test_cifi::h2_hamiltonian();
    const auto dets  = test_cifi::two_orbital_cisd_determinants();
    const double tol = test_cifi::tolerance<float_type>();
    simde::type::determinant_space space(mos, dets);
    auto corr =
      test_cifi::make_tensor<float_type>({4, 4}, ints.ci_hamiltonian());

    SECTION("Same bra and ket") {
        set_integrals<float_type, float_type>(mod);
        const auto H_CI = mod.run_as<pt>(braket_type(space, H, space));
        REQUIRE(tensorwrapper::utilities::holds_type<float_type>(H_CI));
        REQUIRE(approximately_equal(H_CI, corr, tol));
    }

    SECTION("Different bra and ket") {
        set_integrals<float_type, float_type>(mod);

        // The rows of the reference and the double excitation
        simde::type::determinant_space bra(mos, {dets[0], dets[3]});
        const auto H_CI = mod.run_as<pt>(braket_type(bra, H, space));

        const auto full = ints.ci_hamiltonian();
        std::vector<double> rows(full.begin(), full.begin() + 4);
        rows.insert(rows.end(), full.begin() + 12, full.end());
        auto corr_rows = test_cifi::make_tensor<float_type>({2, 4}, rows);
        REQUIRE(tensorwrapper::utilities::holds_type<float_type>(H_CI));
        REQUIRE(approximately_equal(H_CI, corr_rows, tol));
    }

    SECTION("Double one-electron integrals are converted") {
        set_integrals<double, float_type>(mod);
        const auto H_CI = mod.run_as<pt>(braket_type(space, H, space));
        REQUIRE(tensorwrapper::utilities::holds_type<float_type>(H_CI));
        REQUIRE(approximately_equal(H_CI, corr, tol));
    }

    SECTION("Double two-electron integrals are converted") {
        set_integrals<float_type, double>(mod);
        const auto H_CI = mod.run_as<pt>(braket_type(space, H, space));
        REQUIRE(tensorwrapper::utilities::holds_type<float_type>(H_CI));
        REQUIRE(approximately_equal(H_CI, corr, tol));
    }

    SECTION("Throws if the bra and ket have different orbitals") {
        set_integrals<float_type, float_type>(mod);
        auto c = test_cifi::make_tensor({2, 2}, {1.0, 0.0, 0.0, 1.0});
        simde::type::determinant_space other(
          simde::type::mos(test_cifi::h2_aos(), c), dets);
        REQUIRE_THROWS(mod.run_as<pt>(braket_type(space, H, other)));
    }

    SECTION("Throws if the Hamiltonian has an unsupported term") {
        set_integrals<float_type, float_type>(mod);
        simde::type::many_electrons es(2);
        simde::type::T_e_type T_e(es);
        simde::type::J_e_type J_e(es, simde::type::decomposable_e_density{});
        simde::type::electronic_hamiltonian H_J(T_e + J_e);
        REQUIRE_THROWS(mod.run_as<pt>(braket_type(space, H_J, space)));
    }
}

#ifdef ENABLE_SIGMA
TEST_CASE("CIHamiltonian with incompatible types") {
    pluginplay::ModuleManager mm;
    mm.load_plugin<cifi::CIFI>();
    auto& mod = mm.at("CI Hamiltonian");

    // Only doubles are converted to another type
    set_integrals<tensorwrapper::types::idouble, tensorwrapper::types::udouble>(
      mod);
    const auto H = test_cifi::h2_hamiltonian();
    simde::type::determinant_space space(
      test_cifi::h2_mos(), test_cifi::two_orbital_cisd_determinants());
    REQUIRE_THROWS(mod.run_as<pt>(braket_type(space, H, space)));
}
#endif
