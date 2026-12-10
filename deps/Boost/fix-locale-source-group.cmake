# Boost 1.84 Boost.Locale: make libs/locale/CMakeLists.txt configure with CMake >= 4.
#
# The script groups every non-src source of boost_locale under the TREE
# include/boost/locale. That list also contains include/boost/locale.hpp, which is not inside
# that tree, and recent CMake releases reject it with:
#   source_group "<...>/include/boost/locale" is not a prefix of file "<...>/include/boost/locale.hpp"
# locale.hpp is put in the "headers" group by the next line anyway, so leave it out of the TREE call.
#
# Run as: cmake -DBOOST_SOURCE_DIR=<boost source dir> -P fix-locale-source-group.cmake
# Safe to run more than once.

if (NOT BOOST_SOURCE_DIR)
    message(FATAL_ERROR "BOOST_SOURCE_DIR not set")
endif ()

set(_file "${BOOST_SOURCE_DIR}/libs/locale/CMakeLists.txt")
if (NOT EXISTS "${_file}")
    message(STATUS "fix-locale-source-group: ${_file} not found, nothing to do")
    return()
endif ()

file(READ "${_file}" _content)
set(_marker [=[list(FILTER sources_inc INCLUDE REGEX "include/boost/locale/")]=])
string(FIND "${_content}" "${_marker}" _already)
if (NOT _already EQUAL -1)
    message(STATUS "fix-locale-source-group: already applied")
    return()
endif ()

set(_anchor [=[list(FILTER sources_inc EXCLUDE REGEX "^src/")]=])
string(FIND "${_content}" "${_anchor}" _pos)
if (_pos EQUAL -1)
    message(STATUS "fix-locale-source-group: anchor not found, leaving the file unchanged")
    return()
endif ()

string(REPLACE "${_anchor}" "${_anchor}\n${_marker}" _content "${_content}")
file(WRITE "${_file}" "${_content}")
message(STATUS "fix-locale-source-group: patched ${_file}")
