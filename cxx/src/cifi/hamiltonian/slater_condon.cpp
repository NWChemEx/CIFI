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

#include "slater_condon.hpp"
#include <stdexcept>
#include <tensorwrapper/types/floating_point.hpp>

namespace cifi::hamiltonian {
namespace {

using size_type   = std::size_t;
using bitset_type = OccupationString::bitset_type;

constexpr Spin spins[] = {Spin::alpha, Spin::beta};

/// The number of set bits of @p bits below bit @p p
size_type n_set_below(const bitset_type& bits, size_type p) {
    size_type n = 0;
    for(size_type q = 0; q < p; ++q)
        if(bits.test(q)) ++n;
    return n;
}

/** @brief Appends the set bits of @p bits, as spin orbitals, to @p out.
 *
 *  Each one adds to @p parity the number of electrons of @p det it must pass
 *  to reach the front of @p det, skipping those already moved to the front.
 *
 *  @return The number of spin orbitals appended.
 */
size_type move_to_front(const bitset_type& bits, const bitset_type& det,
                        Spin spin, std::vector<SpinOrbital>& out,
                        size_type& parity) {
    size_type n_moved = 0;
    for(auto p = bits.find_first(); p != bitset_type::npos;
        p      = bits.find_next(p)) {
        parity += n_set_below(det, p) - n_moved;
        out.push_back(SpinOrbital{p, spin});
        ++n_moved;
    }
    return n_moved;
}

/// The spin orbitals occupied in both @p bra and @p ket
std::vector<SpinOrbital> common_occupied(const OccupationString& bra,
                                         const OccupationString& ket) {
    std::vector<SpinOrbital> rv;
    for(auto spin : spins) {
        const auto common = bra.occupations(spin) & ket.occupations(spin);
        for(auto p = common.find_first(); p != bitset_type::npos;
            p      = common.find_next(p)) {
            rv.push_back(SpinOrbital{p, spin});
        }
    }
    return rv;
}

/// Does @p bra have the same number of electrons of each spin as @p ket?
bool same_electrons(const OccupationString& bra, const OccupationString& ket) {
    for(auto spin : spins)
        if(bra.n_electrons(spin) != ket.n_electrons(spin)) return false;
    return true;
}

/** @brief @f$(pq|rs)@f$ in spin orbitals.
 *
 *  Zero unless p and q, and r and s, have the same spin.
 */
template<typename FloatType>
FloatType spin_eri(const MOIntegrals<FloatType>& ints, const SpinOrbital& p,
                   const SpinOrbital& q, const SpinOrbital& r,
                   const SpinOrbital& s) {
    if(p.spin != q.spin || r.spin != s.spin) return FloatType(0.0);
    return ints.eri(p.orbital, q.orbital, r.orbital, s.orbital);
}

/// The energy of @p det, @f$\sum_m h_{mm} + \sum_{m<n}\langle mn||mn\rangle@f$
template<typename FloatType>
FloatType same_determinant(const OccupationString& det,
                           const MOIntegrals<FloatType>& ints) {
    const auto occ = common_occupied(det, det);
    FloatType value(0.0);
    for(const auto& m : occ) value += ints.h(m.orbital, m.orbital);
    for(size_type i = 0; i < occ.size(); ++i) {
        const auto& m = occ[i];
        for(size_type j = i + 1; j < occ.size(); ++j) {
            const auto& n = occ[j];
            value += spin_eri(ints, m, m, n, n) - spin_eri(ints, m, n, n, m);
        }
    }
    return value;
}

/// @f$h_{mp} + \sum_n\langle mn||pn\rangle@f$, with phase, for m -> p
template<typename FloatType>
FloatType single_excitation(const OccupationString& bra,
                            const OccupationString& ket, const Excitation& ex,
                            const MOIntegrals<FloatType>& ints) {
    const auto& m = ex.holes[0];
    const auto& p = ex.particles[0];
    if(m.spin != p.spin) return FloatType(0.0);
    FloatType value = ints.h(m.orbital, p.orbital);
    for(const auto& n : common_occupied(bra, ket)) {
        value += spin_eri(ints, m, p, n, n) - spin_eri(ints, m, n, n, p);
    }
    return FloatType(ex.phase) * value;
}

/// @f$\langle mn||pq\rangle@f$, with phase, for m -> p and n -> q
template<typename FloatType>
FloatType double_excitation(const Excitation& ex,
                            const MOIntegrals<FloatType>& ints) {
    const auto& m = ex.holes[0];
    const auto& n = ex.holes[1];
    const auto& p = ex.particles[0];
    const auto& q = ex.particles[1];
    return FloatType(ex.phase) *
           (spin_eri(ints, m, p, n, q) - spin_eri(ints, m, q, n, p));
}

} // namespace

template<typename FloatType>
MOIntegrals<FloatType>::MOIntegrals(size_type n_orbitals, vector_type h,
                                    vector_type eri) :
  m_n_(n_orbitals), m_h_(std::move(h)), m_eri_(std::move(eri)) {
    const auto n2 = n_orbitals * n_orbitals;
    if(m_h_.size() != n2 || m_eri_.size() != n2 * n2) {
        throw std::invalid_argument(
          "Number of integrals is inconsistent with the number of orbitals");
    }
}

Excitation find_excitation(const OccupationString& bra,
                           const OccupationString& ket) {
    bra.excitation_level(ket); // Throws if bra and ket are incompatible

    Excitation rv;
    size_type parity = 0;
    for(auto spin : spins) {
        const auto& bra_bits = bra.occupations(spin);
        const auto& ket_bits = ket.occupations(spin);
        const auto diff      = bra_bits ^ ket_bits;
        move_to_front(diff & bra_bits, bra_bits, spin, rv.holes, parity);
        move_to_front(diff & ket_bits, ket_bits, spin, rv.particles, parity);
    }
    rv.phase = (parity % 2 == 0) ? 1.0 : -1.0;
    return rv;
}

template<typename FloatType>
FloatType matrix_element(const OccupationString& bra,
                         const OccupationString& ket,
                         const MOIntegrals<FloatType>& ints) {
    if(bra.n_orbitals() != ints.n_orbitals() ||
       ket.n_orbitals() != ints.n_orbitals()) {
        throw std::invalid_argument(
          "Determinants and integrals must have the same number of orbitals");
    }
    if(!same_electrons(bra, ket)) return FloatType(0.0);

    switch(bra.excitation_level(ket)) {
        case 0: return same_determinant(bra, ints);
        case 1:
            return single_excitation(bra, ket, find_excitation(bra, ket), ints);
        case 2: return double_excitation(find_excitation(bra, ket), ints);
        default: return FloatType(0.0);
    }
}

#define INSTANTIATE_SLATER_CONDON(FloatType)                   \
    template class MOIntegrals<FloatType>;                     \
    template FloatType matrix_element(const OccupationString&, \
                                      const OccupationString&, \
                                      const MOIntegrals<FloatType>&)

TW_APPLY_FLOATING_POINT_TYPES(INSTANTIATE_SLATER_CONDON);

#undef INSTANTIATE_SLATER_CONDON

} // namespace cifi::hamiltonian
