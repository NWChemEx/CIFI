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

using pt       = cifi::property_types::mo_eri4;
using one_e_pt = cifi::property_types::mos_op_base_mos;
using Catch::Matchers::WithinAbs;

using mos_squared = cifi::type::mos_squared;
using braket_type =
  simde::type::braket<mos_squared, simde::type::v_ee_type, mos_squared>;
using one_e_braket =
  simde::type::braket<simde::type::mos, simde::type::op_base_type,
                      simde::type::mos>;

namespace {

/// The MO ERIs of @p mos, as a function of the four MO indices
auto mo_eris(pluginplay::ModuleManager& mm, const simde::type::mos& mos) {
    mos_squared mos2(mos, mos);
    braket_type pqrs(mos2, simde::type::v_ee_type{}, mos2);
    auto eri = mm.run_as<pt>("MO ERI4", pqrs);
    return [eri](std::size_t p, std::size_t q, std::size_t r, std::size_t s) {
        return wtf::cast::cast<double>(eri.get_element({p, q, r, s}));
    };
}

} // namespace

TEST_CASE("MOERI4") {
    auto mm = test_cifi::load_modules();

    SECTION("Test orbitals") {
        const auto eri = mo_eris(mm, test_cifi::h2_mos());

        // Agrees with the J and K of SCF's DeterminantDriver test for the
        // same orbitals, which for one occupied orbital are both (00|00)
        REQUIRE_THAT(eri(0, 0, 0, 0), WithinAbs(0.76056339681664897, 1E-6));

        // An odd number of the antisymmetric orbital 1 vanishes
        REQUIRE(std::fabs(eri(0, 0, 0, 1)) < 1E-12);
        REQUIRE(std::fabs(eri(1, 1, 1, 0)) < 1E-12);

        // The eight-fold permutational symmetry of real orbitals
        for(std::size_t p = 0; p < 2; ++p)
            for(std::size_t q = 0; q < 2; ++q)
                for(std::size_t r = 0; r < 2; ++r)
                    for(std::size_t s = 0; s < 2; ++s) {
                        const auto value = eri(p, q, r, s);
                        REQUIRE_THAT(eri(q, p, r, s), WithinAbs(value, 1E-12));
                        REQUIRE_THAT(eri(p, q, s, r), WithinAbs(value, 1E-12));
                        REQUIRE_THAT(eri(r, s, p, q), WithinAbs(value, 1E-12));
                    }
    }

    SECTION("SCF orbitals") {
        // For H2's one doubly occupied orbital, the SCF energy is
        // 2 h_00 + (00|00) and its orbital energy is h_00 + (00|00)
        auto h2          = test_cifi::make_h2<simde::type::molecule>();
        const auto ref   = test_cifi::scf_reference(mm, h2, "sto-3g");
        const auto& cmos = ref.psi.orbitals();
        simde::type::mos mos(cmos.from_space(), cmos.transform());
        const auto eri = mo_eris(mm, mos);

        const simde::type::nuclei nuclei = h2.nuclei().as_nuclei();
        simde::type::electron e;
        simde::type::t_e_type t_e(e);
        simde::type::v_en_type v_en(e, nuclei);
        const auto T   = mm.run_as<one_e_pt>("MO integral driver",
                                             one_e_braket(mos, t_e, mos));
        const auto V   = mm.run_as<one_e_pt>("MO integral driver",
                                             one_e_braket(mos, v_en, mos));
        const auto h00 = wtf::cast::cast<double>(T.get_element({0, 0})) +
                         wtf::cast::cast<double>(V.get_element({0, 0}));
        const auto e0 =
          wtf::cast::cast<double>(cmos.diagonalized_matrix().get_element({0}));

        REQUIRE_THAT(2.0 * h00 + eri(0, 0, 0, 0), WithinAbs(ref.e_scf, 1E-8));
        REQUIRE_THAT(h00 + eri(0, 0, 0, 0), WithinAbs(e0, 1E-6));
    }
}
