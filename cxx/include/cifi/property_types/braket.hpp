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

/** @file braket.hpp
 *
 *  Typedefs of the simde::EvaluateBraKet property types used by CI-FI, in the
 *  style of those in simde/evaluate_braket/evaluate_braket.hpp. Modules
 *  satisfying them compute the tensor representation of an operator in the
 *  MOs or in a space of determinants.
 */
#pragma once
#include <cifi/determinant_space.hpp>
#include <cifi/types.hpp>
#include <simde/evaluate_braket/evaluate_braket.hpp>

namespace cifi::property_types {

/// Tensor representation of a one-electron operator in the MOs
using mos_op_base_mos =
  simde::eval_braket<simde::type::mos, simde::type::op_base_type,
                     simde::type::mos>;

/// Electron repulsion integrals in the MOs, in chemists' notation
using mo_eri4 = simde::eval_braket<type::mos_squared, simde::type::v_ee_type,
                                   type::mos_squared>;

/// Tensor representation of the electronic Hamiltonian in a determinant space
using ci_hamiltonian =
  simde::eval_braket<DeterminantSpace, simde::type::electronic_hamiltonian,
                     DeterminantSpace>;

} // namespace cifi::property_types
