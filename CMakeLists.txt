# Copyright 2026 NWChemEx-Project
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
# http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

cmake_minimum_required(VERSION 3.14)

# Downloads common CMake modules used throughout NWChemEx. Included before
# project() so nwx_set_version() is available to compute the version.
include(cmake/get_nwx_cmake.cmake)

#Sets the version.
include(nwx_set_version)
nwx_set_version(cifi_version "${CMAKE_CURRENT_LIST_DIR}")
project(cifi VERSION "${cifi_version}" LANGUAGES CXX)

# Set defaults
include(disable_in_source_builds)
include(set_default_nwx_options)

# Documentation target
include(nwx_cxx_api_docs)
nwx_cxx_api_docs("cxx/include" "cxx/src")

# Dependencies
include(get_dependencies)
get_dependencies(simde)

# Library target
include(nwx_library)
nwx_library(${PROJECT_NAME} "cxx/include" "cxx/src"
    simde
)

# Python module
include(nwx_python_module)
nwx_python_module(${PROJECT_NAME} "cxx/src")

if("${BUILD_TESTING}")
    include(catch2_tests_from_dir)
    catch2_tests_from_dir(
        "test_unit_${PROJECT_NAME}"
        "tests/cxx/unit_tests"
        ${PROJECT_NAME}
        PRIVATE_INCLUDES "cxx/src" "cxx/src/${PROJECT_NAME}"
    )

    include(nwx_python_test)
    nwx_python_test(
        py_unit_test_${PROJECT_NAME}
        "${CMAKE_CURRENT_LIST_DIR}/tests/python/unit_tests/run_unit_tests.py"
    )

    if("${INTEGRATION_TESTING}")
        get_dependencies(nwchemex)
        catch2_tests_from_dir(
            "test_integration_${PROJECT_NAME}"
            "tests/cxx/integration_tests"
            ${PROJECT_NAME} ${NWX_DEP_TARGET_nwchemex}
            PRIVATE_INCLUDES "cxx/src" "cxx/src/${PROJECT_NAME}"
        )

        nwx_python_test(
            py_integration_test_${PROJECT_NAME}
            "${CMAKE_CURRENT_LIST_DIR}/tests/python/integration_tests/run_integration_tests.py"
        )
        # nwchemex has no C++ of its own (LANGUAGES NONE), so it never
        # builds a "nwchemex_python" target -- nwx_python_test's PYTHONPATH
        # (built from NWX_PYTHON_MODULE_DIRS, which only tracks fetched
        # deps' compiled <dep>_python targets) doesn't include its
        # pure-Python python/nwchemex package. Append it directly so
        # integration tests can import it. This is necessary so that
        # `import nwchemex` succeeds under ctest too (pytest picks it up
        # separately via tests/python/conftest.py).
        get_test_property(
            py_integration_test_${PROJECT_NAME} ENVIRONMENT _scf_pit_env
        )
        set_tests_properties(py_integration_test_${PROJECT_NAME} PROPERTIES
            ENVIRONMENT "${_scf_pit_env}:${nwchemex_SOURCE_DIR}/python"
        )
        unset(_scf_pit_env)
    endif()
endif()
