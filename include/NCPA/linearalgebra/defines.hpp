/**
 * @file defines.hpp
 * @brief Internal C++17 type-trait helpers for the `NCPA::linear` module.
 */
#pragma once

#include "NCPA/defines.hpp"
#include "NCPA/types.hpp"

#include <type_traits>

// Legacy macro aliases retained only for backwards compatibility with any
// external code that includes defines.hpp directly.
#define _ENABLE_IF_ELEMENTTYPE_IS_REAL \
    std::enable_if_t<std::is_floating_point_v<ELEMENTTYPE>>
#define _ENABLE_IF_ELEMENTTYPE_IS_COMPLEX \
    std::enable_if_t<NCPA::types::is_complex_v<ELEMENTTYPE>>
#define _ENABLE_IF_ELEMENTTYPE_IS_NUMERIC \
    std::enable_if_t<NCPA::types::is_numeric_v<ELEMENTTYPE>>

#define NCPA_LINEARALGEBRA_DECLARE_GENERIC_TEMPLATE_NO_SUPERCLASS( \
    _CLASSNAME_ )                                                  \
    template<typename ELEMENTTYPE, typename = void>                \
    class _CLASSNAME_ {}

#define NCPA_LINEARALGEBRA_DECLARE_GENERIC_TEMPLATE( _CLASSNAME_,       \
                                                     _SUPERCLASSNAME_ ) \
    template<typename ELEMENTTYPE, typename = void>                     \
    class _CLASSNAME_ : public _SUPERCLASSNAME_<ELEMENTTYPE> {}

#define NCPA_LINEARALGEBRA_DECLARE_SPECIALIZED_TEMPLATE \
    template<typename ELEMENTTYPE>
