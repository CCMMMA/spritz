# Resolve the sprtzpp version.
#
# The version is single-sourced from the repository ``pyproject.toml`` so the
# Python and C++ implementations always report the same release.  For builds
# outside a repository checkout (for example a copied ``src/sprtzpp`` folder)
# the version can be given explicitly with ``-DSPRTZPP_VERSION_OVERRIDE=X.Y.Z``
# or through a one-line ``VERSION`` file next to this project's CMakeLists.txt.

# Directory of this module, captured at include time (inside a function
# CMAKE_CURRENT_LIST_DIR would name the caller).
set(_SPRTZPP_PROJECT_DIR "${CMAKE_CURRENT_LIST_DIR}/..")

set(SPRTZPP_VERSION_OVERRIDE "" CACHE STRING "Explicit sprtzpp version (default: read from ../../pyproject.toml)")

function(sprtzpp_resolve_version out_var)
  set(_root "${_SPRTZPP_PROJECT_DIR}")
  set(_version "")
  if(SPRTZPP_VERSION_OVERRIDE)
    set(_version "${SPRTZPP_VERSION_OVERRIDE}")
    set(_source "SPRTZPP_VERSION_OVERRIDE")
  elseif(EXISTS "${_root}/../../pyproject.toml")
    file(READ "${_root}/../../pyproject.toml" _pyproject)
    string(REGEX MATCH "\nversion = \"([0-9][0-9.]*)\"" _ "\n${_pyproject}")
    set(_version "${CMAKE_MATCH_1}")
    set(_source "pyproject.toml")
  elseif(EXISTS "${_root}/VERSION")
    file(STRINGS "${_root}/VERSION" _version LIMIT_COUNT 1)
    string(STRIP "${_version}" _version)
    set(_source "VERSION file")
  endif()
  if(NOT _version MATCHES "^[0-9]+(\\.[0-9]+)*$")
    message(WARNING "sprtzpp: version not found (no pyproject.toml, VERSION file or SPRTZPP_VERSION_OVERRIDE); using 0.0.0")
    set(_version "0.0.0")
    set(_source "fallback")
  endif()
  # Trigger a re-configure when the version source changes.
  if(EXISTS "${_root}/../../pyproject.toml")
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${_root}/../../pyproject.toml")
  endif()
  message(STATUS "sprtzpp: version ${_version} (${_source})")
  set(${out_var} "${_version}" PARENT_SCOPE)
endfunction()
