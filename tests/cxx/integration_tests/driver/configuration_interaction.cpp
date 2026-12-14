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

using pt = simde::restricted_correlated_energy;
using Catch::Matchers::WithinAbs;

// The correct energies were validated against an independent NumPy
// implementation of CISD (second-quantized phases, antisymmetrized
// spin-orbital integrals) using the same MO integrals.
TEST_CASE("ConfigurationInteraction") {
    auto mm = test_cifi::load_modules();

    SECTION("H2") {
        auto h2        = test_cifi::make_h2<simde::type::molecule>();
        const auto ref = test_cifi::scf_reference(mm, h2, "sto-3g");
        const auto e = test_cifi::scalar(mm.run_as<pt>("CISD", ref.H, ref.psi));

        // With two electrons CISD is full CI. The total energy is
        // -1.1372838225005.
        REQUIRE_THAT(e, WithinAbs(-1.8523867973288832, 1E-8));
        REQUIRE(e < ref.e_scf);
    }

    SECTION("Water") {
        const auto ref =
          test_cifi::scf_reference(mm, test_cifi::water(mm), "sto-3g");
        const auto e = test_cifi::scalar(mm.run_as<pt>("CISD", ref.H, ref.psi));

        // The total energy, i.e., including the nuclear repulsion
        REQUIRE_THAT(e + ref.e_nuclear, WithinAbs(-75.0112232204171, 1E-8));
        REQUIRE(e < ref.e_scf);
    }
}

#ifdef ENABLE_SIGMA
TEMPLATE_TEST_CASE("ConfigurationInteraction with uncertain MOs", "",
                   tensorwrapper::types::udouble,
                   tensorwrapper::types::idouble) {
    using float_type = TestType;
    auto mm          = test_cifi::load_modules();

    // The SCF orbitals, converted to float_type with no uncertainty. The MO
    // integrals are converted to float_type, and "Eigen Solve" diagonalizes
    // the CI Hamiltonian with its Jacobi solver.
    SECTION("H2") {
        auto h2        = test_cifi::make_h2<simde::type::molecule>();
        const auto ref = test_cifi::scf_reference(mm, h2, "sto-3g");
        const auto psi = test_cifi::to_type<float_type>(ref.psi);
        const auto e   = mm.run_as<pt>("CISD", ref.H, psi);

        REQUIRE(tensorwrapper::utilities::holds_type<float_type>(e));
        const auto e_t = test_cifi::scalar_as<float_type>(e);
        REQUIRE_THAT(test_cifi::center(e_t),
                     WithinAbs(-1.8523867973288832, 1E-8));
    }
}

TEST_CASE("ConfigurationInteraction from QCUP SCF") {
    using idouble = tensorwrapper::types::idouble;
    using scf_pt  = simde::restricted_scf;
    using tensorwrapper::types::uq_center;
    using tensorwrapper::types::uq_upper;
    auto mm = test_cifi::load_modules();

    // QCUP SCF's orbitals are intervals, which account for the screening of
    // the ERIs. CI-FI's own integrals are doubles, and are converted.
    const auto water = test_cifi::water(mm);
    const auto ref   = test_cifi::scf_reference(mm, water, "sto-3g");
    simde::type::aos aos(
      mm.at("sto-3g").run_as<simde::MolecularBasisSet>(water));
    const auto&& [e_scf, psi] = mm.run_as<scf_pt>("QCUP SCF", ref.H, aos);
    const auto e              = mm.run_as<pt>("CISD", ref.H, psi);

    REQUIRE(tensorwrapper::utilities::holds_type<idouble>(e));
    const auto e_t    = test_cifi::scalar_as<idouble>(e);
    const auto c      = double(uq_center(e_t)) + ref.e_nuclear;
    const auto radius = double(uq_upper(e_t) - uq_center(e_t));

    // The center is close to the CISD energy without screening, and the
    // interval contains it
    const double corr = -75.0112232204171;
    REQUIRE_THAT(c, WithinAbs(corr, 1E-6));
    REQUIRE(std::fabs(c - corr) <= radius);
}
#endif
