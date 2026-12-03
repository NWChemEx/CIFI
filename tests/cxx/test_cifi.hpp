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

#pragma once
#include <array>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_template_test_macros.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cifi/cifi.hpp>
#include <simde/simde.hpp>
#include <tuple>
#include <type_traits>
#include <vector>

namespace test_cifi {

/// The floating-point types the modules are tested with
#ifdef ENABLE_SIGMA
using float_types = std::tuple<double, float, tensorwrapper::types::udouble,
                               tensorwrapper::types::idouble>;
#else
using float_types = std::tuple<double, float>;
#endif

/// The tolerance for comparing values of type @p FloatType
template<typename FloatType>
constexpr double tolerance() {
    using center_type =
      decltype(tensorwrapper::types::uq_center(std::declval<FloatType>()));
    return std::is_same_v<center_type, float> ? 1E-5 : 1E-12;
}

/// The value of @p x, or its center if it is an uncertain type
template<typename FloatType>
double center(const FloatType& x) {
    return static_cast<double>(tensorwrapper::types::uq_center(x));
}

/// Converts each of @p values to @p FloatType, with no uncertainty
template<typename FloatType>
std::vector<FloatType> convert_values(const std::vector<double>& values) {
    return std::vector<FloatType>(values.begin(), values.end());
}

/// Does @p t hold elements of type @p FloatType?
template<typename FloatType>
bool holds(const simde::type::tensor& t) {
    using tensorwrapper::buffer::make_contiguous;
    using tensorwrapper::buffer::visit_contiguous_buffer;
    auto kernel = [](auto values) {
        using float_type =
          std::remove_cv_t<typename decltype(values)::value_type>;
        return std::is_same_v<float_type, FloatType>;
    };
    return visit_contiguous_buffer(kernel, make_contiguous(t.buffer()));
}

/// The value of the scalar tensor @p t, which holds @p FloatType
template<typename FloatType>
FloatType scalar_as(const simde::type::tensor& t) {
    using tensorwrapper::buffer::get_raw_data;
    using tensorwrapper::buffer::make_contiguous;
    return get_raw_data<FloatType>(make_contiguous(t.buffer()))[0];
}

/// Makes a H nucleus at the point @p x, @p y, @p z
inline auto h_nucleus(double x, double y, double z) {
    return simde::type::nucleus("H", 1ul, 1836.15, x, y, z);
}

/// H2 as a Nuclei, Molecule, or ChemicalSystem object
template<typename ResultType>
ResultType make_h2() {
    using simde::type::chemical_system;
    using simde::type::molecule;
    using simde::type::nuclei;
    if constexpr(std::is_same_v<ResultType, nuclei>) {
        auto h0 = h_nucleus(0.0, 0.0, 0.0);
        auto h1 = h_nucleus(0.0, 0.0, 1.3984);
        return nuclei{h0, h1};
    } else if constexpr(std::is_same_v<ResultType, molecule>) {
        return molecule(0, 1, make_h2<nuclei>());
    } else if constexpr(std::is_same_v<ResultType, chemical_system>) {
        return chemical_system(make_h2<molecule>());
    } else {
        // We know this assert fails if we're in the else statement
        // Getting here means you provided a bad type.
        static_assert(std::is_same_v<ResultType, nuclei>);
    }
}

/// Applies the STO-3G basis to a Nuclei object filled with hydrogens
template<typename NucleiType>
inline auto h_basis(const NucleiType& hydrogens) {
    using ao_basis_type            = chemist::basis_set::AOBasisSetD;
    using atomic_basis_type        = typename ao_basis_type::value_type;
    using shell_type               = typename atomic_basis_type::value_type;
    using contracted_gaussian_type = typename shell_type::cg_type;
    using center_type = typename atomic_basis_type::shell_traits::center_type;

    std::vector<double> h_coefs{0.1543289673, 0.5353281423, 0.4446345422};
    std::vector<double> h_exps{3.425250914, 0.6239137298, 0.1688554040};
    auto cartesian = shell_type::pure_type::pure;
    shell_type::angular_momentum_type l0{0};

    ao_basis_type rv;
    for(std::size_t i = 0; i < hydrogens.size(); ++i) {
        const auto& hi = hydrogens[i];
        center_type coords(hi.x(), hi.y(), hi.z());
        contracted_gaussian_type h_cg(h_coefs.begin(), h_coefs.end(),
                                      h_exps.begin(), h_exps.end(), coords);
        atomic_basis_type h_basis("STO-3G", 1, coords);
        h_basis.add_shell(cartesian, l0, h_cg);
        rv.add_center(h_basis);
    }
    return rv;
}

/// The electronic Hamiltonian of H2, i.e., without the nuclear repulsion
inline auto h2_hamiltonian() {
    simde::type::many_electrons es(2);
    auto h2 = make_h2<simde::type::nuclei>();
    simde::type::T_e_type T_e(es);
    simde::type::V_en_type V_en(es, h2);
    simde::type::V_ee_type V_ee(es, es);
    return simde::type::electronic_hamiltonian(T_e + V_en + V_ee);
}

/// The STO-3G AOs of H2
inline auto h2_aos() {
    auto h2 = make_h2<simde::type::nuclei>();
    return simde::type::aos(h_basis(h2));
}

/** @brief Makes a tensor from a list of values in row-major order.
 *
 *  The values are converted to @p FloatType, with no uncertainty.
 */
template<typename FloatType = double>
auto make_tensor(std::vector<std::size_t> shape,
                 const std::vector<double>& values) {
    const auto elements = convert_values<FloatType>(values);
    return tensorwrapper::utilities::make_tensor(
      std::move(shape), elements.begin(), elements.end());
}

/// The core-guess MO coefficients of H2, i.e., the eigenvectors of h_core
inline auto h2_c() {
    return make_tensor({2, 2}, {-0.565516, -1.07019, -0.565516, 1.07019});
}

/// The core-guess MOs of H2
inline auto h2_mos() { return simde::type::mos(h2_aos(), h2_c()); }

/// The core-guess CMOs of H2, whose energies are the eigenvalues of h_core
inline auto h2_cmos() {
    auto e = make_tensor({2}, {-1.25330893, -0.47506974});
    return simde::type::cmos(std::move(e), h2_aos(), h2_c());
}

/// The (core-guess) restricted SCF wavefunction of H2
inline auto h2_wave_function() {
    using wf_type        = simde::type::rscf_wf;
    using index_set_type = typename wf_type::orbital_index_set_type;
    return wf_type(index_set_type{0}, h2_cmos());
}

/// The CISD determinants of a two-electron, two-orbital system, in the order
/// "CISD space" puts them in
inline auto two_orbital_cisd_determinants() {
    using cifi::Determinant;
    return std::vector<Determinant>{
      Determinant(2, {0}, {0}), Determinant(2, {1}, {0}),
      Determinant(2, {0}, {1}), Determinant(2, {1}, {1})};
}

/** @brief Made up MO integrals of a two-orbital system.
 *
 *  The values are not those of any molecule, but they have the
 *  permutational symmetry of real orbitals, and none of them are zero, so
 *  every Slater-Condon rule contributes to the CI Hamiltonian. The
 *  one-electron integrals are split into a "kinetic" and a "potential" part.
 */
struct TwoOrbitalIntegrals {
    double t00 = 0.6, t01 = 0.05, t11 = 0.9;
    double v00 = -1.9, v01 = -0.15, v11 = -1.4;
    double a = 0.67; // (00|00)
    double b = 0.70; // (11|11)
    double c = 0.66; // (00|11)
    double d = 0.18; // (01|01)
    double e = 0.03; // (00|01)
    double f = 0.02; // (11|01)

    double h00() const { return t00 + v00; }
    double h01() const { return t01 + v01; }
    double h11() const { return t11 + v11; }

    /// The kinetic part of the one-electron integrals
    std::vector<double> t() const { return {t00, t01, t01, t11}; }

    /// The potential part of the one-electron integrals
    std::vector<double> v() const { return {v00, v01, v01, v11}; }

    /// The one-electron integrals
    std::vector<double> h() const { return {h00(), h01(), h01(), h11()}; }

    /// The two-electron integrals, (pq|rs) at ((p * 2 + q) * 2 + r) * 2 + s
    std::vector<double> eri() const {
        std::vector<double> rv(16);
        auto set = [&](std::size_t p, std::size_t q, std::size_t r,
                       std::size_t s, double value) {
            // The eight permutations of real orbitals
            for(auto [i, j, k, l] :
                std::vector<std::array<std::size_t, 4>>{{p, q, r, s},
                                                        {q, p, r, s},
                                                        {p, q, s, r},
                                                        {q, p, s, r},
                                                        {r, s, p, q},
                                                        {s, r, p, q},
                                                        {r, s, q, p},
                                                        {s, r, q, p}}) {
                rv[((i * 2 + j) * 2 + k) * 2 + l] = value;
            }
        };
        set(0, 0, 0, 0, a);
        set(1, 1, 1, 1, b);
        set(0, 0, 1, 1, c);
        set(0, 1, 0, 1, d);
        set(0, 0, 0, 1, e);
        set(1, 1, 0, 1, f);
        return rv;
    }

    /** @brief The CI Hamiltonian in two_orbital_cisd_determinants().
     *
     *  Worked out by hand from the Slater-Condon rules, row-major.
     */
    std::vector<double> ci_hamiltonian() const {
        const double h_ref = 2.0 * h00() + a;   // <00|H|00>
        const double h_s   = h00() + h11() + c; // singly excited diagonal
        const double h_dd  = 2.0 * h11() + b;   // doubly excited diagonal
        const double r_s   = h01() + e;         // reference-single coupling
        const double s_d   = h01() + f;         // single-double coupling
        return {h_ref, r_s, r_s, d,   r_s, h_s, d,   s_d,
                r_s,   d,   h_s, s_d, d,   s_d, s_d, h_dd};
    }
};

} // namespace test_cifi
