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

/** @file slater_condon.hpp
 *
 *  Evaluates matrix elements of the electronic Hamiltonian between two
 *  determinants with the Slater-Condon rules.
 *
 *  The templates are explicitly instantiated, in slater_condon.cpp, for each
 *  of TensorWrapper's floating-point types.
 */
#pragma once
#include <cstddef>
#include <simde/types.hpp>
#include <vector>

namespace cifi::hamiltonian {

using chemist::Spin;
using chemist::wavefunction::OccupationString;

/** @brief The MO integrals of an electronic Hamiltonian.
 *
 *  Holds the one-electron integrals @f$h_{pq}@f$ and the two-electron
 *  integrals @f$(pq|rs)@f$, in chemists' notation, of real spatial orbitals.
 *  Both are stored densely in row-major order.
 *
 *  @tparam FloatType The type of the integrals, e.g., double or an uncertain
 *                    type. Must be one of TensorWrapper's floating-point
 *                    types.
 */
template<typename FloatType>
class MOIntegrals {
public:
    /// Type of the integrals
    using value_type = FloatType;

    /// Type used for indexing
    using size_type = std::size_t;

    /// Type of the storage of the integrals
    using vector_type = std::vector<value_type>;

    /** @brief Wraps the provided integrals.
     *
     *  @param[in] n_orbitals The number of spatial orbitals.
     *  @param[in] h The one-electron integrals, row-major, such that
     *               `h[p * n_orbitals + q]` is @f$h_{pq}@f$.
     *  @param[in] eri The two-electron integrals, row-major, such that
     *                 `eri[((p * n + q) * n + r) * n + s]` is @f$(pq|rs)@f$,
     *                 where n is @p n_orbitals.
     *
     *  @throw std::invalid_argument if @p h does not have n_orbitals squared
     *                               elements or @p eri does not have
     *                               n_orbitals to the fourth elements. Strong
     *                               throw guarantee.
     */
    MOIntegrals(size_type n_orbitals, vector_type h, vector_type eri);

    /// The number of spatial orbitals. No throw guarantee.
    size_type n_orbitals() const noexcept { return m_n_; }

    /// The one-electron integral @f$h_{pq}@f$. No bounds checks.
    const value_type& h(size_type p, size_type q) const noexcept {
        return m_h_[p * m_n_ + q];
    }

    /// The two-electron integral @f$(pq|rs)@f$. No bounds checks.
    const value_type& eri(size_type p, size_type q, size_type r,
                          size_type s) const noexcept {
        return m_eri_[((p * m_n_ + q) * m_n_ + r) * m_n_ + s];
    }

private:
    /// The number of spatial orbitals
    size_type m_n_;

    /// The one-electron integrals
    vector_type m_h_;

    /// The two-electron integrals
    vector_type m_eri_;
};

/// A spatial orbital and a spin
struct SpinOrbital {
    /// The index of the spatial orbital
    std::size_t orbital;

    /// The spin
    Spin spin;

    /// Are the spatial orbitals and spins the same? No throw guarantee.
    bool operator==(const SpinOrbital& rhs) const noexcept {
        return orbital == rhs.orbital && spin == rhs.spin;
    }
};

/** @brief The excitation which turns one determinant into another.
 *
 *  The holes are the spin orbitals occupied in the bra but not the ket, and
 *  the particles those occupied in the ket but not the bra. Both are in the
 *  canonical order of OccupationString, *i.e.*, @f$\alpha@f$ before @f$\beta@f$
 *  and ascending within a spin, and the i-th hole is paired with the i-th
 *  particle.
 *
 *  The phase is the sign picked up by moving the holes, in order, to the
 *  front of the bra and the particles, in order, to the front of the ket.
 */
struct Excitation {
    /// The spin orbitals occupied in the bra only
    std::vector<SpinOrbital> holes;

    /// The spin orbitals occupied in the ket only
    std::vector<SpinOrbital> particles;

    /// The phase of the excitation, +1 or -1
    double phase = 1.0;
};

/** @brief Works out the excitation turning @p bra into @p ket.
 *
 *  @param[in] bra The determinant the electrons are excited from.
 *  @param[in] ket The determinant the electrons are excited to.
 *
 *  @return The holes, particles, and phase of the excitation.
 *
 *  @throw std::invalid_argument if @p bra and @p ket do not have the same
 *                               number of orbitals and of electrons of each
 *                               spin. Strong throw guarantee.
 */
Excitation find_excitation(const OccupationString& bra,
                           const OccupationString& ket);

/** @brief Evaluates @f$\langle bra|\hat{H}|ket\rangle@f$.
 *
 *  The Hamiltonian is the electronic Hamiltonian whose MO integrals are
 *  @p ints. Determinants differing by more than two electrons, or with
 *  different numbers of electrons of either spin, do not interact.
 *
 *  @tparam FloatType The type of the integrals, and of the matrix element.
 *
 *  @param[in] bra The determinant in the bra.
 *  @param[in] ket The determinant in the ket.
 *  @param[in] ints The MO integrals of the Hamiltonian.
 *
 *  @return The matrix element.
 *
 *  @throw std::invalid_argument if @p bra, @p ket, and @p ints do not all
 *                               have the same number of orbitals. Strong
 *                               throw guarantee.
 */
template<typename FloatType>
FloatType matrix_element(const OccupationString& bra,
                         const OccupationString& ket,
                         const MOIntegrals<FloatType>& ints);

} // namespace cifi::hamiltonian
