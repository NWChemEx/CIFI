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

/** @file tensor_utilities.hpp
 *
 *  Utilities for working with tensors whose floating-point types are only
 *  known at runtime, e.g., doubles or uncertain types.
 *
 *  Tensors of different floating-point types can not be combined, and WTF
 *  does not yet convert between them. Like SCF, CI-FI handles tensors of mixed
 *  types by converting those holding doubles to the type of the others, with
 *  no uncertainty. Any other combination of types is an error.
 */
#pragma once
#include <optional>
#include <simde/types.hpp>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace cifi::detail_ {

/// Does @p t hold doubles? Throws if @p t has no elements.
inline bool holds_doubles(const simde::type::tensor& t) {
    using tensorwrapper::buffer::make_contiguous;
    using tensorwrapper::buffer::visit_contiguous_buffer;
    auto kernel = [](auto values) {
        using float_type =
          std::remove_cv_t<typename decltype(values)::value_type>;
        return std::is_same_v<float_type, double>;
    };
    return visit_contiguous_buffer(kernel, make_contiguous(t.buffer()));
}

/// The tensor whose type @p t is converted to, when it is the only one
inline const simde::type::tensor& type_guide(const simde::type::tensor& t) {
    return t;
}

/** @brief Picks the floating-point type which a set of tensors is used in.
 *
 *  @param[in] t The first tensor.
 *  @param[in] ts The remaining tensors.
 *
 *  @return The first tensor which does not hold doubles, or, if they all
 *          hold doubles, the last one. The other tensors are converted to
 *          its type with AsTypeOf.
 */
template<typename... Args>
const simde::type::tensor& type_guide(const simde::type::tensor& t,
                                      const Args&... ts) {
    return holds_doubles(t) ? type_guide(ts...) : t;
}

/** @brief A tensor, converted to the floating-point type of another one.
 *
 *  The tensor is used as is if it already has the type, so it is only copied
 *  when it must be converted. Otherwise it must hold doubles, each of which
 *  becomes an element of the new type with no uncertainty.
 *
 *  The tensor being converted must outlive *this.
 */
class AsTypeOf {
public:
    /// Type of the tensors
    using tensor_type = simde::type::tensor;

    /** @brief Converts @p t to the floating-point type of @p like.
     *
     *  @param[in] t The tensor to convert.
     *  @param[in] like The tensor whose floating-point type @p t is
     *                  converted to.
     *
     *  @throw std::runtime_error if @p t has neither the type of @p like
     *                            nor double. Strong throw guarantee.
     */
    AsTypeOf(const tensor_type& t, const tensor_type& like) : m_pt_(&t) {
        using tensorwrapper::buffer::make_contiguous;
        using tensorwrapper::buffer::visit_contiguous_buffer;
        const auto& buffer = make_contiguous(t.buffer());

        auto like_kernel = [&](auto like_values) {
            using float_type =
              std::remove_cv_t<typename decltype(like_values)::value_type>;
            auto t_kernel = [&](auto t_values) {
                using t_type =
                  std::remove_cv_t<typename decltype(t_values)::value_type>;
                if constexpr(std::is_same_v<t_type, double> &&
                             !std::is_same_v<float_type, double>) {
                    std::vector<float_type> elements;
                    elements.reserve(t_values.size());
                    for(const auto x : t_values)
                        elements.push_back(float_type(x));
                    const auto& shape = buffer.shape();
                    std::vector<std::size_t> extents;
                    for(std::size_t i = 0; i < shape.rank(); ++i)
                        extents.push_back(shape.extent(i));
                    m_converted_.emplace(tensorwrapper::utilities::make_tensor(
                      extents, elements.begin(), elements.end()));
                } else if constexpr(!std::is_same_v<t_type, float_type>) {
                    throw std::runtime_error(
                      "Tensors must hold doubles or the type they are "
                      "converted to");
                }
            };
            visit_contiguous_buffer(t_kernel, buffer);
        };
        visit_contiguous_buffer(like_kernel, make_contiguous(like.buffer()));
    }

    /// The converted tensor. No throw guarantee.
    const tensor_type& get() const noexcept {
        return m_converted_ ? *m_converted_ : *m_pt_;
    }

private:
    /// The tensor being converted
    const tensor_type* m_pt_;

    /// The converted copy of *m_pt_, if it needed to be converted
    std::optional<tensor_type> m_converted_;
};

/** @brief The elements of @p t, which must be of type @p FloatType.
 *
 *  The elements are in the order they are stored, which is row-major.
 *
 *  @tparam FloatType The type of the elements of @p t.
 *
 *  @param[in] t The tensor whose elements are returned. Must outlive the
 *               returned span.
 *
 *  @return A read-only view of the elements of @p t.
 *
 *  @throw ??? If the elements of @p t are not of type @p FloatType. Strong
 *             throw guarantee.
 */
template<typename FloatType>
std::span<const FloatType> elements(const simde::type::tensor& t) {
    using tensorwrapper::buffer::get_raw_data;
    using tensorwrapper::buffer::make_contiguous;
    return get_raw_data<FloatType>(make_contiguous(t.buffer()));
}

} // namespace cifi::detail_
