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

#include "transform.hpp"
#include <tensorwrapper/utilities/floating_point_conversion.hpp>

namespace cifi::transform {
namespace {

const auto desc = R"(
MO Electron Repulsion Integrals
-------------------------------

Computes the electron repulsion integrals (ERIs) in a set of MOs, in chemists'
notation, by transforming the ERIs in the AOs the MOs are expanded in one
index at a time:

.. math::

   (pq|rs) = \sum_{\mu\nu\lambda\sigma} C_{\mu p} C_{\nu q}
             (\mu\nu|\lambda\sigma) C_{\lambda r} C_{\sigma s}

where the transformation of each index is that of the corresponding MOs of
the bra and the ket. "AO ERI4" computes :math:`(\mu\nu|\lambda\sigma)`.

The ERIs and the MOs may hold doubles or another floating-point type, e.g.,
an uncertain type. Those holding doubles are converted to the other type,
with no uncertainty. Any other combination of types is an error.
)";

} // namespace

using simde::type::tensor;
using tensorwrapper::utilities::AsTypeOf;
using tensorwrapper::utilities::type_guide;

using pt      = simde::MOERI4;
using ao_pt   = simde::ERI4;
using ao_type = simde::type::aos_squared;

using ao_braket_type =
  simde::type::braket<ao_type, simde::type::v_ee_type, ao_type>;

MODULE_CTOR(MOERI4) {
    description(desc);
    satisfies_property_type<pt>();
    add_submodule<ao_pt>("AO ERI4").set_description(
      "Computes the electron repulsion integrals in the AOs");
}

MODULE_RUN(MOERI4) {
    const auto& [braket]       = pt::unwrap_inputs(inputs);
    const auto& [p_mos, q_mos] = braket.bra();
    const auto& [r_mos, s_mos] = braket.ket();

    ao_type bra(p_mos.from_space(), q_mos.from_space());
    ao_type ket(r_mos.from_space(), s_mos.from_space());
    ao_braket_type eri_ao(bra, braket.op(), ket);
    const auto& eri = submods.at("AO ERI4").run_as<ao_pt>(eri_ao);

    const auto& like = type_guide(eri, p_mos.transform(), q_mos.transform(),
                                  r_mos.transform(), s_mos.transform());
    const AsTypeOf c_p(p_mos.transform(), like);
    const AsTypeOf c_q(q_mos.transform(), like);
    const AsTypeOf c_r(r_mos.transform(), like);
    const AsTypeOf c_s(s_mos.transform(), like);

    // The DSL copies both operands of a product before contracting them, so
    // the products are formed with multiplication_assignment instead. The two
    // tensors alternate between holding the input and the output of a step,
    // and the input of a step is released once the next step no longer needs
    // it, so at most two intermediates are alive at once.
    tensor t0, t1;
    {
        // Tensors of different floating-point types can not be contracted.
        // The converted ERIs are only needed for the first step.
        const AsTypeOf eri_t(eri, like);
        t0.multiplication_assignment("p,n,l,s", c_p.get()("m,p"),
                                     eri_t.get()("m,n,l,s"));
    }
    t1.multiplication_assignment("p,q,l,s", c_q.get()("n,q"), t0("p,n,l,s"));
    t0 = tensor();
    t0.multiplication_assignment("p,q,r,s", c_r.get()("l,r"), t1("p,q,l,s"));
    t1 = tensor();
    t1.multiplication_assignment("p,q,r,t", c_s.get()("s,t"), t0("p,q,r,s"));

    auto rv = results();
    return pt::wrap_results(rv, std::move(t1));
}

} // namespace cifi::transform
