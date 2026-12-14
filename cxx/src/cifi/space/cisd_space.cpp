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

#include "space.hpp"
#include <vector>

namespace cifi::space {
namespace {

using chemist::Spin;
using chemist::wavefunction::OccupationString;

const auto desc = R"(
CISD Determinant Space
----------------------

Builds the determinants of a configuration interaction with single and double
excitations (CISD): the reference determinant and every determinant obtained
from it by moving one or two electrons from occupied to virtual orbitals.
Excitations preserve the number of electrons of each spin, so the double
excitations are the :math:`\alpha\beta`, :math:`\alpha\alpha`, and
:math:`\beta\beta` ones.

The reference is a restricted determinant, so the same orbitals are occupied
by :math:`\alpha` and :math:`\beta` electrons. The orbitals occupied in the
reference are the occupied orbitals and the remaining orbitals of the
reference are the virtual orbitals. No orbitals are frozen.

The determinants are ordered as: the reference; the :math:`\alpha` single
excitations; the :math:`\beta` single excitations; the :math:`\alpha\beta`
double excitations; the :math:`\alpha\alpha` double excitations; and the
:math:`\beta\beta` double excitations. Within a block, an excitation of
electrons from :math:`i` to :math:`a` and from :math:`j` to :math:`b` is
ordered by :math:`i`, then :math:`a`, then :math:`j`, then :math:`b`. For the
same-spin double excitations :math:`i<j` and :math:`a<b`.
)";

using size_type = OccupationString::size_type;
using indices   = OccupationString::index_vector;

/// Appends the single excitations of @p ref with spin @p spin to @p dets
void add_singles(const OccupationString& ref, Spin spin, const indices& occ,
                 const indices& vir, std::vector<OccupationString>& dets) {
    for(auto i : occ) {
        for(auto a : vir) {
            auto det = ref;
            det.excite(spin, i, a);
            dets.push_back(std::move(det));
        }
    }
}

/// Appends the double excitations of @p ref with one electron of each spin
void add_opposite_spin_doubles(const OccupationString& ref, const indices& occ,
                               const indices& vir,
                               std::vector<OccupationString>& dets) {
    for(auto i : occ) {
        for(auto a : vir) {
            for(auto j : occ) {
                for(auto b : vir) {
                    auto det = ref;
                    det.excite(Spin::alpha, i, a);
                    det.excite(Spin::beta, j, b);
                    dets.push_back(std::move(det));
                }
            }
        }
    }
}

/// Appends the double excitations of @p ref with both electrons of spin @p s
void add_same_spin_doubles(const OccupationString& ref, Spin s,
                           const indices& occ, const indices& vir,
                           std::vector<OccupationString>& dets) {
    for(size_type i = 0; i < occ.size(); ++i) {
        for(size_type a = 0; a < vir.size(); ++a) {
            for(size_type j = i + 1; j < occ.size(); ++j) {
                for(size_type b = a + 1; b < vir.size(); ++b) {
                    auto det = ref;
                    det.excite(s, occ[i], vir[a]);
                    det.excite(s, occ[j], vir[b]);
                    dets.push_back(std::move(det));
                }
            }
        }
    }
}

} // namespace

using pt = simde::restricted_ci_space;

MODULE_CTOR(CISDSpace) {
    description(desc);
    satisfies_property_type<pt>();
}

MODULE_RUN(CISDSpace) {
    const auto& [psi] = pt::unwrap_inputs(inputs);

    // CI only needs the transformation, not the orbital energies
    const auto& cmos = psi.orbitals();
    simde::type::mos mos(cmos.from_space(), cmos.transform());
    const auto n_mos = mos.size();

    const auto& occupied = psi.orbital_indices();
    indices occ(occupied.begin(), occupied.end());
    indices vir;
    for(size_type p = 0; p < n_mos; ++p)
        if(!occupied.count(p)) vir.push_back(p);

    const OccupationString ref(n_mos, occ, occ);
    std::vector<OccupationString> dets{ref};
    add_singles(ref, Spin::alpha, occ, vir, dets);
    add_singles(ref, Spin::beta, occ, vir, dets);
    add_opposite_spin_doubles(ref, occ, vir, dets);
    add_same_spin_doubles(ref, Spin::alpha, occ, vir, dets);
    add_same_spin_doubles(ref, Spin::beta, occ, vir, dets);

    simde::type::determinant_space space(std::move(mos), std::move(dets));
    auto rv = results();
    return pt::wrap_results(rv, std::move(space));
}

} // namespace cifi::space
