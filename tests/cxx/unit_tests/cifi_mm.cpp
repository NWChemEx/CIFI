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

#include "../test_cifi.hpp"
#include <array>
#include <string>
#include <vector>

namespace {

// Stands in for a module from another plugin. It only needs to satisfy the
// property type; wiring never runs it.
template<typename PropertyType>
struct StubProvider : pluginplay::ModuleBase {
    StubProvider() : pluginplay::ModuleBase(this) {
        satisfies_property_type<PropertyType>();
    }

private:
    result_map_type run_(input_map_type, submodule_map_type) const override {
        return results();
    }
};

// Stand-ins for the plugins CI-FI gets default submodules from
class FakeIntegrals : public pluginplay::Plugin {
public:
    FakeIntegrals() {
        set_name("integrals");
        add_module<StubProvider<simde::aos_op_base_aos>>("AO integral driver");
        add_module<StubProvider<simde::ERI4>>("ERI4");
    }
};

class FakeSCF : public pluginplay::Plugin {
public:
    FakeSCF() {
        set_name("scf");
        add_module<StubProvider<simde::EigenSolve>>("Eigen Solve");
    }
};

// (module, submodule, provider plugin, provider) for every default CI-FI
// records
const std::vector<std::array<std::string, 4>> wiring{
  {"MO integral driver", "AO integrals", "integrals", "AO integral driver"},
  {"MO ERI4", "AO ERI4", "integrals", "ERI4"},
  {"CISD", "Eigensolver", "scf", "Eigen Solve"}};

} // namespace

TEST_CASE("CI-FI plugin") {
    cifi::CIFI plugin;
    const auto& modules = plugin.get_modules();

    SECTION("Identity") {
        REQUIRE(plugin.name() == "cifi");
        using provider_list = cifi::CIFI::provider_list_type;
        provider_list corr{"integrals", "scf"};
        REQUIRE(plugin.preferred_providers() == corr);
    }

    SECTION("Modules") {
        for(std::string key : {"CISD", "CISD space", "CI Hamiltonian",
                               "MO integral driver", "MO ERI4"}) {
            REQUIRE(modules.count(key) == 1);
            REQUIRE_FALSE(modules.at(key)->is_driver());
        }
    }

    SECTION("Defaults set across subdirectories") {
        auto submod = [&](const std::string& mod, const std::string& key) {
            return modules.at(mod)->submods().at(key).value();
        };
        REQUIRE(submod("CISD", "Determinant space") ==
                *modules.at("CISD space"));
        REQUIRE(submod("CISD", "CI Hamiltonian") ==
                *modules.at("CI Hamiltonian"));
        REQUIRE(submod("CI Hamiltonian", "One-electron integrals") ==
                *modules.at("MO integral driver"));
        REQUIRE(submod("CI Hamiltonian", "Two-electron integrals") ==
                *modules.at("MO ERI4"));
    }

    pluginplay::ModuleManager mm;
    mm.load_plugin<cifi::CIFI>();

    SECTION("No providers loaded") {
        mm.wire_defaults();
        for(const auto& [module, submod, plugin_name, provider] : wiring) {
            REQUIRE_FALSE(mm.at(module).submods().at(submod).has_module());
        }
    }

    SECTION("All providers loaded") {
        mm.load_plugin<FakeIntegrals>();
        mm.load_plugin<FakeSCF>();
        mm.wire_defaults();
        for(const auto& [module, submod, plugin_name, provider] : wiring) {
            const auto& request = mm.at(module).submods().at(submod);
            REQUIRE(request.has_module());
            REQUIRE(request.uuid() == mm.at({plugin_name, provider}).uuid());
        }
    }
}
