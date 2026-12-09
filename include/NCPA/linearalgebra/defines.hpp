/**
 * @file NCPA/linearalgebra/defines.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief Type-trait and template declaration helper macros for `NCPA::linear`.
 *
 * Defines convenience SFINAE and class-template declaration macros used
 * across the `NCPA::linear` linear algebra module and retained for
 * backwards compatibility with external code.
 *
 * @code{.cpp}
 * #include "NCPA/linearalgebra/defines.hpp"
 *
 * NCPA_LINEARALGEBRA_DECLARE_GENERIC_TEMPLATE_NO_SUPERCLASS( CustomContainer );
 *
 * NCPA_LINEARALGEBRA_DECLARE_SPECIALIZED_TEMPLATE
 * class CustomContainer<ELEMENTTYPE, _ENABLE_IF_ELEMENTTYPE_IS_NUMERIC> {
 *     // Numeric specialization
 * };
 * @endcode
 */
#pragma once

#include "NCPA/defines.hpp"
#include "NCPA/types.hpp"

#include <type_traits>

// Legacy macro aliases retained only for backwards compatibility with any
// external code that includes defines.hpp directly.

/**
 * @brief SFINAE constraint enabling a template only for floating-point `ELEMENTTYPE`.
 */
#define _ENABLE_IF_ELEMENTTYPE_IS_REAL \
    std::enable_if_t<std::is_floating_point_v<ELEMENTTYPE>>

/**
 * @brief SFINAE constraint enabling a template only for `std::complex` `ELEMENTTYPE`.
 */
#define _ENABLE_IF_ELEMENTTYPE_IS_COMPLEX \
    std::enable_if_t<NCPA::types::is_complex_v<ELEMENTTYPE>>

/**
 * @brief SFINAE constraint enabling a template for any numeric (real or complex) `ELEMENTTYPE`.
 */
#define _ENABLE_IF_ELEMENTTYPE_IS_NUMERIC \
    std::enable_if_t<NCPA::types::is_numeric_v<ELEMENTTYPE>>

/**
 * @brief Declares a primary SFINAE-enabled linear algebra class template with no base class.
 * @param \_CLASSNAME\_ Name of the class template to declare.
 */
#define NCPA_LINEARALGEBRA_DECLARE_GENERIC_TEMPLATE_NO_SUPERCLASS( \
    _CLASSNAME_ )                                                  \
    template<typename ELEMENTTYPE, typename = void>                \
    class _CLASSNAME_ {}

/**
 * @brief Declares a primary SFINAE-enabled linear algebra class template inheriting from a base template.
 * @param \_CLASSNAME\_ Name of the derived class template to declare.
 * @param \_SUPERCLASSNAME\_ Name of the base class template parameterized on `ELEMENTTYPE`.
 */
#define NCPA_LINEARALGEBRA_DECLARE_GENERIC_TEMPLATE( _CLASSNAME_,       \
                                                     _SUPERCLASSNAME_ ) \
    template<typename ELEMENTTYPE, typename = void>                     \
    class _CLASSNAME_ : public _SUPERCLASSNAME_<ELEMENTTYPE> {}

/**
 * @brief Expands to `template<typename ELEMENTTYPE>` for specializing linear algebra templates.
 */
#define NCPA_LINEARALGEBRA_DECLARE_SPECIALIZED_TEMPLATE \
    template<typename ELEMENTTYPE>
