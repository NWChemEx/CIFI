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

using pt = simde::restricted_ci_space;

using chemist::wavefunction::OccupationString;
using wf_type   = simde::type::rscf_wf;
using index_set = typename wf_type::orbital_index_set_type;

namespace {

/// A reference with four orbitals, of which @p occ are occupied
auto four_orbital_reference(const index_set& occ) {
    // The STO-3G AOs of four H atoms, so there are four AOs
    auto h4 = test_cifi::make_h2<simde::type::nuclei>();
    h4.push_back(test_cifi::h_nucleus(0.0, 0.0, 3.0));
    h4.push_back(test_cifi::h_nucleus(0.0, 0.0, 4.3984));
    simde::type::aos aos(test_cifi::h_basis(h4));

    std::vector<double> c(16, 0.0);
    for(std::size_t i = 0; i < 4; ++i) c[i * 4 + i] = 1.0;
    auto e = test_cifi::make_tensor({4}, {-1.0, -0.5, 0.5, 1.0});
    simde::type::cmos cmos(std::move(e), aos,
                           test_cifi::make_tensor({4, 4}, c));
    return wf_type(occ, std::move(cmos));
}

} // namespace

TEST_CASE("CISDSpace") {
    pluginplay::ModuleManager mm;
    mm.load_plugin<cifi::CIFI>();
    auto& mod = mm.at("CISD space");

    SECTION("Two electrons in two orbitals") {
        const auto psi   = test_cifi::h2_wave_function();
        const auto space = mod.run_as<pt>(psi);

        // The orbitals of the space are the reference's, as MOs
        const auto& cmos = psi.orbitals();
        simde::type::mos mos(cmos.from_space(), cmos.transform());
        REQUIRE(space.orbitals() == mos);

        const auto corr = test_cifi::two_orbital_cisd_determinants();
        REQUIRE(std::vector<OccupationString>(space.begin(), space.end()) ==
                corr);
    }

    SECTION("Four electrons in four orbitals") {
        const auto psi   = four_orbital_reference(index_set{0, 1});
        const auto space = mod.run_as<pt>(psi);

        // 1 reference + 2 * (2 * 2) singles + (2 * 2)^2 opposite-spin doubles
        // + 2 * (1 * 1) same-spin doubles
        REQUIRE(space.size() == 27);

        // The first determinant of each block
        REQUIRE(space.at(0) == OccupationString(4, {0, 1}, {0, 1}));
        REQUIRE(space.at(1) == OccupationString(4, {2, 1}, {0, 1}));
        REQUIRE(space.at(5) == OccupationString(4, {0, 1}, {2, 1}));
        REQUIRE(space.at(9) == OccupationString(4, {2, 1}, {2, 1}));
        REQUIRE(space.at(25) == OccupationString(4, {2, 3}, {0, 1}));
        REQUIRE(space.at(26) == OccupationString(4, {0, 1}, {2, 3}));

        // The order within a block: i, then a, then j, then b
        REQUIRE(space.at(2) == OccupationString(4, {3, 1}, {0, 1}));
        REQUIRE(space.at(3) == OccupationString(4, {0, 2}, {0, 1}));
        REQUIRE(space.at(10) == OccupationString(4, {2, 1}, {3, 1}));
        REQUIRE(space.at(11) == OccupationString(4, {2, 1}, {0, 2}));

        // No determinant appears twice
        for(std::size_t i = 0; i < space.size(); ++i)
            for(std::size_t j = i + 1; j < space.size(); ++j)
                REQUIRE(space.at(i) != space.at(j));
    }

    SECTION("Virtual orbitals are those unoccupied in the reference") {
        const auto psi   = four_orbital_reference(index_set{0, 2});
        const auto space = mod.run_as<pt>(psi);
        REQUIRE(space.size() == 27);
        REQUIRE(space.at(0) == OccupationString(4, {0, 2}, {0, 2}));
        REQUIRE(space.at(1) == OccupationString(4, {1, 2}, {0, 2}));
        REQUIRE(space.at(25) == OccupationString(4, {1, 3}, {0, 2}));
    }
}
