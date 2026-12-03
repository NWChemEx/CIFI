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
#include "../test_cifi.hpp"
#include <chemcache/chemcache.hpp>
#include <integrals/integrals.hpp>
#include <nux/nux.hpp>
#include <scf/scf.hpp>
#include <string>
#include <vector>
#include <wtf/cast/cast.hpp>

namespace test_cifi {

/// Loads CI-FI and the plugins its modules are tested against
inline pluginplay::ModuleManager load_modules() {
    auto rv = std::make_shared<parallelzone::runtime::RuntimeView>();
    pluginplay::ModuleManager mm(rv);
    mm.load_plugin<cifi::CIFI>();
    mm.load_plugin<scf::SCF>();
    mm.load_plugin<integrals::Integrals>();
    mm.load_plugin<nux::NUX>();
    mm.load_plugin<chemcache::ChemCache>();
    mm.wire_defaults();

    // Converge the reference tightly, so the CI energies are reproducible
    mm.change_input("Loop", "energy tolerance", 1.0E-8);
    mm.change_input("Loop", "density tolerance", 1.0E-8);
    mm.change_input("Loop", "gradient tolerance", 1.0E-8);
    return mm;
}

/// The value of the scalar tensor @p t
inline double scalar(const simde::type::tensor& t) {
    return wtf::cast::cast<double>(t.get_element({}));
}

/// What a CI calculation needs from the SCF calculation it is based on
struct Reference {
    /// The electronic Hamiltonian
    simde::type::electronic_hamiltonian H;

    /// The converged SCF wavefunction
    simde::type::rscf_wf psi;

    /// The SCF electronic energy
    double e_scf;

    /// The nuclear-nuclear repulsion
    double e_nuclear;
};

/// Runs an SCF calculation on @p mol in the basis set @p basis
inline Reference scf_reference(pluginplay::ModuleManager& mm,
                               const simde::type::molecule& mol,
                               const std::string& basis) {
    using ham_pt =
      simde::Convert<simde::type::hamiltonian, simde::type::chemical_system>;
    using basis_pt = simde::MolecularBasisSet;
    using scf_pt   = scf::property_types::restricted_scf;
    using v_nn_pt  = simde::charge_charge_interaction;

    simde::type::chemical_system sys(mol);
    auto& ham_mod = mm.at("Born-Oppenheimer approximation");
    const auto H  = ham_mod.run_as<ham_pt>(sys);

    simde::type::aos aos(mm.at(basis).run_as<basis_pt>(mol));
    const auto H_e        = H.electronic_hamiltonian();
    const auto&& [e, psi] = mm.run_as<scf_pt>("SCF Driver", H_e, aos);

    // Hold the nuclei, as the charges are a view of them
    const simde::type::nuclei nuclei = mol.nuclei().as_nuclei();
    simde::type::charges qs;
    for(const auto q : nuclei.charges()) qs.push_back(q.as_point_charge());
    const auto e_nuc = mm.at("Coulomb's Law").run_as<v_nn_pt>(qs, qs);

    return Reference{H_e, psi, scalar(e), scalar(e_nuc)};
}

/// Converts the doubles in @p t to @p FloatType, with no uncertainty
template<typename FloatType>
simde::type::tensor to_type(const simde::type::tensor& t) {
    using tensorwrapper::buffer::get_raw_data;
    using tensorwrapper::buffer::make_contiguous;
    const auto& buffer = make_contiguous(t.buffer());
    const auto values  = get_raw_data<double>(buffer);
    const auto& shape  = buffer.shape();
    std::vector<std::size_t> extents;
    for(std::size_t i = 0; i < shape.rank(); ++i)
        extents.push_back(shape.extent(i));
    const std::vector<FloatType> elements(values.begin(), values.end());
    return tensorwrapper::utilities::make_tensor(extents, elements.begin(),
                                                 elements.end());
}

/// @p psi, with its orbitals and orbital energies converted to @p FloatType
template<typename FloatType>
simde::type::rscf_wf to_type(const simde::type::rscf_wf& psi) {
    const auto& cmos = psi.orbitals();
    simde::type::cmos cmos_t(to_type<FloatType>(cmos.diagonalized_matrix()),
                             cmos.from_space(),
                             to_type<FloatType>(cmos.transform()));
    return simde::type::rscf_wf(psi.orbital_indices(), std::move(cmos_t));
}

/// Water, as defined by NUX's molecule database
inline auto water(pluginplay::ModuleManager& mm) {
    using mol_pt = simde::MoleculeFromString;
    return mm.at("NWX Molecules").run_as<mol_pt>(std::string("water"));
}

} // namespace test_cifi
