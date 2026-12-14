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
#include "hamiltonian/slater_condon.hpp"
#include <cmath>

using Catch::Matchers::WithinAbs;
using chemist::Spin;
using chemist::wavefunction::OccupationString;
using cifi::hamiltonian::Excitation;
using cifi::hamiltonian::find_excitation;
using cifi::hamiltonian::matrix_element;
using cifi::hamiltonian::MOIntegrals;
using cifi::hamiltonian::SpinOrbital;

using spin_orbitals = std::vector<SpinOrbital>;

TEMPLATE_LIST_TEST_CASE("MOIntegrals", "", test_cifi::float_types) {
    using float_type   = TestType;
    using ints_type    = MOIntegrals<float_type>;
    const auto convert = test_cifi::convert_values<float_type>;
    const double tol   = test_cifi::tolerance<float_type>();
    using test_cifi::center;
    test_cifi::TwoOrbitalIntegrals ints;
    ints_type mo_ints(2, convert(ints.h()), convert(ints.eri()));

    SECTION("Ctor") {
        REQUIRE(mo_ints.n_orbitals() == 2);
        REQUIRE_THROWS_AS(ints_type(3, convert(ints.h()), convert(ints.eri())),
                          std::invalid_argument);
        REQUIRE_THROWS_AS(ints_type(2, convert(ints.h()), convert({1.0})),
                          std::invalid_argument);
    }

    SECTION("h") {
        REQUIRE_THAT(center(mo_ints.h(0, 0)), WithinAbs(ints.h00(), tol));
        REQUIRE_THAT(center(mo_ints.h(0, 1)), WithinAbs(ints.h01(), tol));
        REQUIRE_THAT(center(mo_ints.h(1, 0)), WithinAbs(ints.h01(), tol));
        REQUIRE_THAT(center(mo_ints.h(1, 1)), WithinAbs(ints.h11(), tol));
    }

    SECTION("eri") {
        REQUIRE_THAT(center(mo_ints.eri(0, 0, 0, 0)), WithinAbs(ints.a, tol));
        REQUIRE_THAT(center(mo_ints.eri(1, 1, 1, 1)), WithinAbs(ints.b, tol));
        REQUIRE_THAT(center(mo_ints.eri(1, 1, 0, 0)), WithinAbs(ints.c, tol));
        REQUIRE_THAT(center(mo_ints.eri(1, 0, 0, 1)), WithinAbs(ints.d, tol));
        REQUIRE_THAT(center(mo_ints.eri(0, 1, 0, 0)), WithinAbs(ints.e, tol));
        REQUIRE_THAT(center(mo_ints.eri(0, 1, 1, 1)), WithinAbs(ints.f, tol));
    }
}

TEST_CASE("find_excitation") {
    const SpinOrbital a0{0, Spin::alpha}, a1{1, Spin::alpha},
      a2{2, Spin::alpha}, a3{3, Spin::alpha}, b0{0, Spin::beta},
      b1{1, Spin::beta};

    SECTION("No excitation") {
        OccupationString det(4, {0, 1}, {0});
        auto ex = find_excitation(det, det);
        REQUIRE(ex.holes.empty());
        REQUIRE(ex.particles.empty());
        REQUIRE(ex.phase == 1.0);
    }

    SECTION("Single excitation, no electrons passed") {
        auto ex = find_excitation(OccupationString(4, {0, 1}, {0}),
                                  OccupationString(4, {2, 1}, {0}));
        // The ket's 2 must pass its 1 to reach the front
        REQUIRE(ex.holes == spin_orbitals{a0});
        REQUIRE(ex.particles == spin_orbitals{a2});
        REQUIRE(ex.phase == -1.0);
    }

    SECTION("Single excitation, beta") {
        auto ex = find_excitation(OccupationString(4, {0}, {0}),
                                  OccupationString(4, {0}, {1}));
        REQUIRE(ex.holes == spin_orbitals{b0});
        REQUIRE(ex.particles == spin_orbitals{b1});
        REQUIRE(ex.phase == 1.0);
    }

    SECTION("Same-spin double excitation") {
        auto ex = find_excitation(OccupationString(4, {0, 1}, {}),
                                  OccupationString(4, {2, 3}, {}));
        REQUIRE(ex.holes == spin_orbitals{a0, a1});
        REQUIRE(ex.particles == spin_orbitals{a2, a3});
        REQUIRE(ex.phase == 1.0);
    }

    SECTION("Opposite-spin double excitation") {
        // |0a 1a 0b> -> |1a 2a 1b>: the ket's 2a passes its 1a
        auto ex = find_excitation(OccupationString(4, {0, 1}, {0}),
                                  OccupationString(4, {1, 2}, {1}));
        REQUIRE(ex.holes == spin_orbitals{a0, b0});
        REQUIRE(ex.particles == spin_orbitals{a2, b1});
        REQUIRE(ex.phase == -1.0);
    }

    SECTION("Throws if the determinants are incompatible") {
        REQUIRE_THROWS_AS(find_excitation(OccupationString(4, {0}, {0}),
                                          OccupationString(4, {0, 1}, {})),
                          std::invalid_argument);
    }
}

TEMPLATE_LIST_TEST_CASE("matrix_element", "", test_cifi::float_types) {
    using float_type   = TestType;
    using ints_type    = MOIntegrals<float_type>;
    const auto convert = test_cifi::convert_values<float_type>;
    const double tol   = test_cifi::tolerance<float_type>();
    using test_cifi::center;
    test_cifi::TwoOrbitalIntegrals ints;
    ints_type mo_ints(2, convert(ints.h()), convert(ints.eri()));
    const auto dets = test_cifi::two_orbital_cisd_determinants();
    const auto corr = ints.ci_hamiltonian();

    SECTION("Two-orbital CISD Hamiltonian") {
        // Covers the diagonal, single, and double excitation rules, including
        // the double excitation between the two single excitations
        for(std::size_t i = 0; i < 4; ++i) {
            for(std::size_t j = 0; j < 4; ++j) {
                const auto value = matrix_element(dets[i], dets[j], mo_ints);
                REQUIRE_THAT(center(value), WithinAbs(corr[i * 4 + j], tol));
            }
        }
    }

    SECTION("Same-spin exchange") {
        // |0a 1a>, i.e., the triplet: h00 + h11 + (00|11) - (01|10)
        OccupationString triplet(2, {0, 1}, {});
        const auto corr_e = ints.h00() + ints.h11() + ints.c - ints.d;
        const auto value  = matrix_element(triplet, triplet, mo_ints);
        REQUIRE_THAT(center(value), WithinAbs(corr_e, tol));
    }

    SECTION("Determinants with different numbers of electrons of a spin") {
        OccupationString ab(2, {0}, {0});
        OccupationString aa(2, {0, 1}, {});
        REQUIRE(center(matrix_element(ab, aa, mo_ints)) == 0.0);
    }

    SECTION("Determinants differing by more than two electrons") {
        // Six orbitals so a triple excitation is possible; the integrals are
        // never read for it
        ints_type ints6(6, std::vector<float_type>(36, float_type(1.0)),
                        std::vector<float_type>(1296, float_type(1.0)));
        OccupationString bra(6, {0, 1}, {0});
        OccupationString ket(6, {2, 3}, {4});
        REQUIRE(center(matrix_element(bra, ket, ints6)) == 0.0);
    }

    SECTION("Throws if the number of orbitals differs") {
        OccupationString det(3, {0}, {0});
        REQUIRE_THROWS_AS(matrix_element(det, det, mo_ints),
                          std::invalid_argument);
    }
}

#ifdef ENABLE_SIGMA
TEST_CASE("matrix_element with uncertain integrals") {
    using udouble = tensorwrapper::types::udouble;
    test_cifi::TwoOrbitalIntegrals ints;

    // h00 and (00|00) are uncertain
    auto h   = test_cifi::convert_values<udouble>(ints.h());
    auto eri = test_cifi::convert_values<udouble>(ints.eri());
    h[0]     = udouble(ints.h00(), 0.02);
    eri[0]   = udouble(ints.a, 0.01);
    MOIntegrals<udouble> mo_ints(2, std::move(h), std::move(eri));

    // 2 h00 + (00|00). Both electrons see the same h00, so its uncertainty
    // is doubled rather than added in quadrature.
    OccupationString ref(2, {0}, {0});
    const auto value = matrix_element(ref, ref, mo_ints);
    REQUIRE_THAT(value.mean(), WithinAbs(2.0 * ints.h00() + ints.a, 1E-14));
    REQUIRE_THAT(value.sd(), WithinAbs(std::hypot(2.0 * 0.02, 0.01), 1E-14));

    // <00|H|01> = h01 + (00|01) is certain
    const auto r_s =
      matrix_element(ref, OccupationString(2, {0}, {1}), mo_ints);
    REQUIRE_THAT(r_s.mean(), WithinAbs(ints.h01() + ints.e, 1E-14));
    REQUIRE(r_s.sd() == 0.0);
}
#endif
