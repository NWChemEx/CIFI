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

#include "hamiltonian.hpp"
#include "slater_condon.hpp"
#include <span>
#include <stdexcept>
#include <tensorwrapper/utilities/floating_point_conversion.hpp>
#include <type_traits>
#include <vector>

namespace cifi::hamiltonian {
namespace {

const auto desc = R"(
CI Hamiltonian
--------------

Builds the tensor representation of the electronic Hamiltonian in a space of
determinants, i.e., the CI Hamiltonian:

.. math::

   H_{IJ} = \langle \Phi_I \mid \hat{H} \mid \Phi_J \rangle

where :math:`\Phi_I` (:math:`\Phi_J`) is the :math:`I`-th (:math:`J`-th)
determinant of the bra (ket). The elements are evaluated with the
Slater-Condon rules from the MO integrals of the terms of the Hamiltonian:
"One-electron integrals" computes those of the kinetic energy and the
electron-nuclear attraction and "Two-electron integrals" those of the
electron-electron repulsion. Any other term in the Hamiltonian is an error.

The bra and the ket must have the same orbitals, which must be real.

The CI Hamiltonian has the floating-point type of the MO integrals, e.g.,
double or an uncertain type. The integrals of the terms may hold doubles or
another type. Those holding doubles are converted to the other type, with no
uncertainty. Any other combination of types is an error.
)";

using simde::type::tensor;
using tensorwrapper::utilities::AsTypeOf;
using tensorwrapper::utilities::elements;
using tensorwrapper::utilities::holds_doubles;

using one_e_pt = simde::mos_op_base_mos;
using two_e_pt = simde::MOERI4;

using one_e_braket =
  simde::type::braket<simde::type::mos, simde::type::op_base_type,
                      simde::type::mos>;
using two_e_braket =
  simde::type::braket<simde::type::mos_squared, simde::type::v_ee_type,
                      simde::type::mos_squared>;

/** @brief Computes the MO integrals of a term of the Hamiltonian.
 *
 *  The terms of the Hamiltonian are many-electron operators. Each is replaced
 *  by the corresponding one- or two-electron operator, whose MO integrals are
 *  computed with the matching submodule. Unsupported terms throw.
 */
class TermVisitor : public chemist::qm_operator::OperatorVisitor {
public:
    using submodule_map = pluginplay::type::submodule_map;

    TermVisitor(const simde::type::mos& mos, submodule_map& submods) :
      m_pmos_(&mos), m_psubmods_(&submods) {}

    // Terms not overridden below fall through to the base, which throws
    using chemist::qm_operator::OperatorVisitor::run;

    void run(const simde::type::T_e_type&) override {
        one_electron_(simde::type::t_e_type(simde::type::electron{}));
    }

    void run(const simde::type::V_en_type& V_en) override {
        const auto& nuclei = V_en.get_rhs_particle().as_nuclei();
        one_electron_(simde::type::v_en_type(simde::type::electron{}, nuclei));
    }

    void run(const simde::type::V_ee_type&) override {
        simde::type::mos_squared mos2(*m_pmos_, *m_pmos_);
        two_e_braket pqrs(mos2, simde::type::v_ee_type{}, mos2);
        auto& mod     = m_psubmods_->at("Two-electron integrals");
        m_integrals   = mod.run_as<two_e_pt>(pqrs);
        m_is_two_body = true;
    }

    /// The MO integrals of the last term visited
    tensor m_integrals;

    /// Is the last term visited a two-electron operator?
    bool m_is_two_body = false;

private:
    template<typename OpType>
    void one_electron_(const OpType& op) {
        one_e_braket pq(*m_pmos_, op, *m_pmos_);
        auto& mod     = m_psubmods_->at("One-electron integrals");
        m_integrals   = mod.run_as<one_e_pt>(pq);
        m_is_two_body = false;
    }

    const simde::type::mos* m_pmos_;
    submodule_map* m_psubmods_;
};

/// A term of the Hamiltonian: its coefficient and its MO integrals
struct Term {
    double coefficient;
    tensor integrals;
    bool is_two_body;
};

/// The coefficients and MO integrals of the terms of @p H in @p mos
std::vector<Term> mo_terms(const simde::type::electronic_hamiltonian& H,
                           const simde::type::mos& mos,
                           pluginplay::type::submodule_map& submods) {
    std::vector<Term> rv;
    TermVisitor visitor(mos, submods);
    for(std::size_t i = 0; i < H.size(); ++i) {
        H.get_operator(i).visit(visitor);
        rv.push_back(Term{static_cast<double>(H.coefficient(i)),
                          std::move(visitor.m_integrals),
                          visitor.m_is_two_body});
    }
    return rv;
}

/// The tensor whose floating-point type all of @p terms are converted to
const tensor& type_guide(const std::vector<Term>& terms) {
    for(const auto& term : terms)
        if(!holds_doubles(term.integrals)) return term.integrals;
    return terms.front().integrals;
}

/** @brief Builds the CI Hamiltonian from the MO integrals of @p terms.
 *
 *  The elements of the CI Hamiltonian are of type FloatType, which is that
 *  of the elements of the tensor visited. The integrals are converted to it.
 */
class BuildCIHamiltonian {
public:
    BuildCIHamiltonian(const std::vector<Term>& terms, const tensor& like,
                       const simde::type::determinant_space& bra,
                       const simde::type::determinant_space& ket) :
      m_pterms_(&terms), m_plike_(&like), m_pbra_(&bra), m_pket_(&ket) {}

    template<typename FloatType>
    tensor operator()(std::span<FloatType>) const {
        using float_type = std::remove_cv_t<FloatType>;
        const auto ints  = mo_integrals_<float_type>();

        // When the bra and ket are the same space the matrix is symmetric
        const auto& bra      = *m_pbra_;
        const auto& ket      = *m_pket_;
        const bool symmetric = (bra == ket);
        const auto n_bra     = bra.size();
        const auto n_ket     = ket.size();
        std::vector<float_type> H_IJ(n_bra * n_ket, float_type(0.0));
        for(std::size_t I = 0; I < n_bra; ++I) {
            for(std::size_t J = symmetric ? I : 0; J < n_ket; ++J) {
                auto value = matrix_element(bra.at(I), ket.at(J), ints);
                if(symmetric) H_IJ[J * n_ket + I] = value;
                H_IJ[I * n_ket + J] = std::move(value);
            }
        }

        using tensorwrapper::utilities::make_tensor;
        return make_tensor({n_bra, n_ket}, H_IJ);
    }

private:
    /// Sums the MO integrals of the terms, weighted by their coefficients
    template<typename FloatType>
    MOIntegrals<FloatType> mo_integrals_() const {
        const auto n = m_pbra_->orbitals().size();
        std::vector<FloatType> h(n * n, FloatType(0.0));
        std::vector<FloatType> eri(n * n * n * n, FloatType(0.0));
        for(const auto& term : *m_pterms_) {
            const AsTypeOf integrals(term.integrals, *m_plike_);
            const auto values = elements<FloatType>(integrals.get());
            auto& total       = term.is_two_body ? eri : h;
            if(values.size() != total.size()) {
                throw std::runtime_error(
                  "The number of MO integrals is inconsistent with the number "
                  "of MOs");
            }
            const FloatType c(term.coefficient);
            for(std::size_t j = 0; j < total.size(); ++j)
                total[j] += c * values[j];
        }
        return MOIntegrals<FloatType>(n, std::move(h), std::move(eri));
    }

    const std::vector<Term>* m_pterms_;
    const tensor* m_plike_;
    const simde::type::determinant_space* m_pbra_;
    const simde::type::determinant_space* m_pket_;
};

} // namespace

using pt = simde::ci_hamiltonian;

MODULE_CTOR(CIHamiltonian) {
    description(desc);
    satisfies_property_type<pt>();
    add_submodule<one_e_pt>("One-electron integrals")
      .set_description("Computes one-electron operators in the MOs");
    add_submodule<two_e_pt>("Two-electron integrals")
      .set_description("Computes the electron repulsion integrals in the MOs");
}

MODULE_RUN(CIHamiltonian) {
    const auto& [braket] = pt::unwrap_inputs(inputs);
    const auto& bra      = braket.bra();
    const auto& ket      = braket.ket();
    if(!(bra.orbitals() == ket.orbitals())) {
        throw std::runtime_error("The bra and ket must have the same orbitals");
    }

    const auto terms = mo_terms(braket.op(), bra.orbitals(), submods);
    if(terms.empty()) {
        throw std::runtime_error("The Hamiltonian must have at least one term");
    }

    // The CI Hamiltonian is built in the floating-point type of the integrals
    using tensorwrapper::buffer::make_contiguous;
    using tensorwrapper::buffer::visit_contiguous_buffer;
    const auto& like = type_guide(terms);
    BuildCIHamiltonian kernel(terms, like, bra, ket);
    auto H_CI = visit_contiguous_buffer(kernel, make_contiguous(like.buffer()));

    auto rv = results();
    return pt::wrap_results(rv, std::move(H_CI));
}

} // namespace cifi::hamiltonian
