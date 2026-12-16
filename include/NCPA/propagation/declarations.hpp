/**
 * @file NCPA/propagation/declarations.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 15, 2026
 * @version 1.1.0
 * @brief Forward declarations and shared type aliases for `NCPA::propagation`.
 *
 * Declares the core grid, axis-slice, and polymorphic propagation model types
 * shared across parabolic equation, normal mode, wavenumber integration, and
 * other acoustic propagation backends.
 *
 * @code{.cpp}
 * #include "NCPA/propagation/declarations.hpp"
 *
 * using namespace NCPA::propagation;
 *
 * model_ptr_t model;  // Polymorphic handle to any PropagationModel subclass
 * @endcode
 */
#pragma once

#include <complex>
#include <cstddef>
#include <memory>
#include "NCPA/strings.hpp"

namespace NCPA {
    namespace propagation {

        /**
         * @brief Supported parabolic equation starter formulations.
         */
        enum class starter_t {
            INVALID = 0,     ///< Uninitialized or invalid starter type.
            SELF,            ///< Padé self-starter.
            GAUSSIAN_NARROW, ///< Narrow-angle Gaussian starter.
            GAUSSIAN_WIDE1,  ///< First-order wide-angle Gaussian starter.
            GAUSSIAN_WIDE2,  ///< Second-order wide-angle Gaussian starter.
            GAUSSIAN_WIDE3,  ///< Third-order wide-angle Gaussian starter.
            USER             ///< User-supplied starter field.
        };

        template<size_t N, typename T = std::complex<double>>
        struct FieldGrid;

        struct AxisValue;

        class PropagationModel;

        class SteppingModel;

        template<size_t DIMS, typename output_type = std::complex<double>>
        class FieldPropagationModel;

        template<size_t DIMS, typename output_type = std::complex<double>>
        class SteppingFieldPropagationModel;

        template<size_t DIMS, typename output_type = std::complex<double>>
        class ParabolicEquationModel;

        class generic_starter;
        class gaussian_starter;
        class self_starter;
        class user_starter;
        class ParabolicEquationStarter;

        /// @brief Owning smart pointer to a polymorphic `PropagationModel`.
        using model_ptr_t = std::unique_ptr<PropagationModel>;

        /**
         * @brief Converts a `starter_t` value to a human-readable description.
         * @param starter Starter type enumeration value.
         * @return Descriptive string representation of @p starter.
         * @throws std::out_of_range If @p starter is not recognized.
         */
        static std::string to_string( starter_t starter ) {
            switch (starter) {
                case starter_t::SELF:
                    return "self";
                case starter_t::GAUSSIAN_NARROW:
                    return "gaussian (narrow)";
                case starter_t::GAUSSIAN_WIDE1:
                    return "gaussian (wide 1)";
                case starter_t::GAUSSIAN_WIDE2:
                    return "gaussian (wide 2)";
                case starter_t::GAUSSIAN_WIDE3:
                    return "gaussian (wide 3)";
                // case starter_t::MODAL:
                //     return "modal";
                case starter_t::USER:
                    return "user";
                // case starter_t::SYMMETRIC_SELF:
                //     return "self (symmetric)";
                default:
                    throw std::out_of_range( "Unrecognized starter" );
            }
        }

        /**
         * @brief Parses a case-insensitive string into a `starter_t` value.
         * @param str Starter name string (e.g., `"self"`, `"wide1"`,
         *        `"wide2"`, `"wide3"`, `"narrow"`, `"user"`).
         * @param starter Output reference receiving the parsed `starter_t`.
         * @throws std::out_of_range If @p str does not match any supported
         *         starter name.
         */
        static void from_string( const std::string& str, starter_t& starter ) {
            std::string lc = strings::to_lower( str );
            if (strings::starts_with( lc, "self" )) {
                starter = starter_t::SELF;
            } else if (strings::ends_with( lc, "wide1" )) {
                starter = starter_t::GAUSSIAN_WIDE1;
            } else if (strings::ends_with( lc, "wide2" )) {
                starter = starter_t::GAUSSIAN_WIDE2;
            } else if (strings::ends_with( lc, "wide3" )) {
                starter = starter_t::GAUSSIAN_WIDE3;
            } else if (strings::ends_with( lc, "narrow" )) {
                starter = starter_t::GAUSSIAN_NARROW;
            // } else if (strings::starts_with( lc, "modal" )) {
            //     starter = starter_t::MODAL;
            } else if (strings::starts_with( lc, "user" )) {
                starter = starter_t::USER;
            // } else if (strings::starts_with( lc, "symmetric" )) {
            //     starter = starter_t::SYMMETRIC_SELF;
            } else {
                throw std::out_of_range( "Unrecognized starter string" );
            }
        }

    }  // namespace propagation
}  // namespace NCPA
