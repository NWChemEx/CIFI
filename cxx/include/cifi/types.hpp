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

/** @file types.hpp
 *
 *  Typedefs of the types used in CI-FI's property types, in addition to those
 *  SimDE defines in simde::type.
 */
#pragma once
#include <simde/types.hpp>
#include <utility>

namespace cifi::type {

/// Type of the space of products of two MOs, the MO analog of aos_squared
using mos_squared = std::pair<simde::type::mos, simde::type::mos>;

} // namespace cifi::type
