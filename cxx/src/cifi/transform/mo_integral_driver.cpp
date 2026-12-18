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
MO Integral Driver
------------------

Computes the tensor representation of a one-electron operator :math:`\hat{O}`
in a set of MOs by transforming its tensor representation in the AOs the MOs
are expanded in:

.. math::

   O_{pq} = \sum_{\mu\nu} C_{\mu p} O_{\mu\nu} C_{\nu q}

where :math:`C` is the transformation from the AOs to the MOs of the bra (for
:math:`p`) or of the ket (for :math:`q`). "AO integrals" computes
:math:`O_{\mu\nu}`, so the operators this module supports are those that
submodule supports.

The integrals and the MOs may hold doubles or another floating-point type,
e.g., an uncertain type. Those holding doubles are converted to the other
type, with no uncertainty. Any other combination of types is an error.
)";

} // namespace

using simde::type::tensor;
using tensorwrapper::utilities::AsTypeOf;
using tensorwrapper::utilities::type_guide;

using pt    = simde::mos_op_base_mos;
using ao_pt = simde::aos_op_base_aos;

using ao_braket_type =
  simde::type::braket<simde::type::aos, simde::type::op_base_type,
                      simde::type::aos>;

MODULE_CTOR(MOIntegralDriver) {
    description(desc);
    satisfies_property_type<pt>();
    add_submodule<ao_pt>("AO integrals")
      .set_description("Computes the operator in the AOs");
}

MODULE_RUN(MOIntegralDriver) {
    const auto& [braket] = pt::unwrap_inputs(inputs);
    const auto& bra      = braket.bra();
    const auto& ket      = braket.ket();

    ao_braket_type o_mn(bra.from_space(), braket.op(), ket.from_space());
    const auto& o_ao = submods.at("AO integrals").run_as<ao_pt>(o_mn);

    // Tensors of different floating-point types can not be contracted
    const auto& like = type_guide(o_ao, bra.transform(), ket.transform());
    const AsTypeOf o(o_ao, like);
    const AsTypeOf c_bra(bra.transform(), like);
    const AsTypeOf c_ket(ket.transform(), like);

    // The DSL copies both operands of a product before contracting them, so
    // the products are formed with multiplication_assignment instead
    tensor o_half, o_mo;
    o_half.multiplication_assignment("p,n", c_bra.get()("m,p"), o.get()("m,n"));
    o_mo.multiplication_assignment("p,q", o_half("p,n"), c_ket.get()("n,q"));

    auto rv = results();
    return pt::wrap_results(rv, std::move(o_mo));
}

} // namespace cifi::transform
