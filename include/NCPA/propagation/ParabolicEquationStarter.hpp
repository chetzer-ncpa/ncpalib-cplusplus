/**
 * @file NCPA/propagation/ParabolicEquationStarter.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 15, 2026
 * @brief Value-semantics facade for parabolic equation starter fields.
 *
 * Defines `NCPA::propagation::ParabolicEquationStarter`, a polymorphic wrapper
 * owning a `generic_starter` engine and providing static factory methods for
 * constructing supported starter formulations.
 *
 * @code{.cpp}
 * #include "NCPA/propagation/ParabolicEquationStarter.hpp"
 *
 * auto starter = NCPA::propagation::ParabolicEquationStarter::gaussian(
 *     NCPA::propagation::starter_t::GAUSSIAN_WIDE1, z, 0.0, k0 );
 * const auto& field = starter.vector();
 * @endcode
 */
#pragma once

#include "NCPA/arrays.hpp"
#include "NCPA/cloneable.hpp"
#include "NCPA/linearalgebra.hpp"
#include "NCPA/propagation/declarations.hpp"
#include "NCPA/propagation/gaussian_starter.hpp"
#include "NCPA/propagation/generic_starter.hpp"

#include <complex>
#include <memory>
#include <stdexcept>
#include <vector>

namespace NCPA {
    namespace propagation {

        /**
         * @brief Polymorphic value-semantics wrapper for parabolic equation
         *        starter fields.
         *
         * Wraps an owning `std::unique_ptr<generic_starter>` engine and exposes
         * uniform accessors (`ntheta()`, `nz()`, `type()`, `vector()`,
         * `linear_vector()`) plus static builder methods (`build()`,
         * `gaussian()`).
         */
        class ParabolicEquationStarter {
            public:
                /// @brief Default constructor creating an empty starter.
                ParabolicEquationStarter() = default;

                /**
                 * @brief Constructs a starter taking ownership of @p ptr.
                 * @param ptr Owning pointer to a concrete `generic_starter`
                 *        engine.
                 */
                ParabolicEquationStarter(
                    std::unique_ptr<generic_starter> ptr ) :
                    _ptr( std::move( ptr ) ) {}

                /**
                 * @brief Constructs a starter by polymorphically cloning
                 *        @p starter.
                 * @param starter Existing starter engine to clone.
                 */
                ParabolicEquationStarter( const generic_starter& starter ) :
                    _ptr( starter.clone() ) {}

                /**
                 * @brief Copy constructor performing a deep polymorphic clone.
                 * @param other Starter to copy.
                 */
                ParabolicEquationStarter(
                    const ParabolicEquationStarter& other ) :
                    _ptr( other._ptr ? other._ptr->clone() : nullptr ) {}

                /// @brief Defaulted move constructor.
                ParabolicEquationStarter( ParabolicEquationStarter&& ) noexcept
                    = default;

                /// @brief Defaulted destructor.
                ~ParabolicEquationStarter() = default;

                /**
                 * @brief Copy assignment operator performing a deep clone.
                 * @param other Starter to copy.
                 * @return Reference to `*this`.
                 */
                ParabolicEquationStarter& operator=(
                    const ParabolicEquationStarter& other ) {
                    if (this != &other) {
                        _ptr = other._ptr ? other._ptr->clone() : nullptr;
                    }
                    return *this;
                }

                /// @brief Defaulted move assignment operator.
                ParabolicEquationStarter& operator=(
                    ParabolicEquationStarter&& ) noexcept
                    = default;

                /**
                 * @brief Returns the number of azimuth slices in the starter.
                 * @return Number of azimuth slices, or `0` if empty.
                 */
                size_t ntheta() const { return ( _ptr ? _ptr->ntheta() : 0 ); }

                /**
                 * @brief Returns the number of altitude grid points per slice.
                 * @return Altitude grid length, or `0` if empty.
                 */
                virtual size_t nz() const { return ( _ptr ? _ptr->nz() : 0 ); }

                /**
                 * @brief Returns the `starter_t` type of the wrapped starter.
                 * @return Starter type, or `starter_t::INVALID` if empty.
                 */
                virtual starter_t type() const {
                    return ( _ptr ? _ptr->type() : starter_t::INVALID );
                }

                /**
                 * @brief Returns a const reference to the starter field vector.
                 * @return Const reference to the complex starter values (or an
                 *         empty vector if uninitialized).
                 */
                virtual const std::vector<std::complex<double>>& vector()
                    const {
                    static const std::vector<std::complex<double>> empty_vec {};
                    return ( _ptr ? _ptr->vector() : empty_vec );
                }

                /**
                 * @brief Returns a linear-algebra vector view over the starter
                 *        field (or an empty dense vector if uninitialized).
                 * @return Complex `NCPA::linear::Vector` view of the starter.
                 */
                virtual NCPA::linear::Vector<std::complex<double>>
                    linear_vector() {
                    return ( _ptr ? _ptr->linear_vector()
                                  : NCPA::linear::Vector<
                                        std::complex<double>>::dense( 0 ) );
                }

                /**
                 * @brief Generic factory dispatching to the appropriate
                 *        concrete starter builder for @p starter_type.
                 * @tparam Args Argument types forwarded to the builder.
                 * @param starter_type Desired starter formulation.
                 * @param args Constructor/builder arguments for the starter.
                 * @return Constructed `ParabolicEquationStarter`.
                 * @throws std::out_of_range If @p starter_type is not yet
                 *         supported.
                 */
                template<typename... Args>
                static ParabolicEquationStarter build( starter_t starter_type,
                                                       Args... args ) {
                    switch (starter_type) {
                        case starter_t::GAUSSIAN_NARROW:
                        case starter_t::GAUSSIAN_WIDE1:
                        case starter_t::GAUSSIAN_WIDE2:
                        case starter_t::GAUSSIAN_WIDE3:
                            return ParabolicEquationStarter::gaussian(
                                starter_type, args... );
                        default:
                            break;
                    }
                    throw std::out_of_range( "Starter not yet supported" );
                }

                /**
                 * @brief Builds a Gaussian starter with per-azimuth source
                 *        altitudes.
                 * @param flavor Gaussian starter variant.
                 * @param z Altitude grid vector (m).
                 * @param zs Source height vector, one entry per azimuth slice
                 *        (m).
                 * @param k0 Reference acoustic wavenumber (rad/m).
                 * @return Constructed `ParabolicEquationStarter`.
                 */
                static ParabolicEquationStarter gaussian(
                    starter_t flavor, const std::vector<double>& z,
                    const std::vector<double>& zs, double k0 ) {
                    auto ptr = std::make_unique<gaussian_starter>();
                    ptr->build( flavor, z, zs, k0 );
                    return ParabolicEquationStarter( std::move( ptr ) );
                }

                /**
                 * @brief Builds a Gaussian starter with a single source
                 *        altitude across @p ntheta azimuth slices.
                 * @param flavor Gaussian starter variant.
                 * @param z Altitude grid vector (m).
                 * @param zs Source height (m).
                 * @param k0 Reference acoustic wavenumber (rad/m).
                 * @param ntheta Number of azimuth slices (defaults to `1`).
                 * @return Constructed `ParabolicEquationStarter`.
                 */
                static ParabolicEquationStarter gaussian(
                    starter_t flavor, const std::vector<double>& z, double zs,
                    double k0, size_t ntheta = 1 ) {
                    auto ptr = std::make_unique<gaussian_starter>();
                    ptr->build( flavor, z, zs, k0, ntheta );
                    return ParabolicEquationStarter( std::move( ptr ) );
                }

            private:
                std::unique_ptr<generic_starter> _ptr;
        };

    }  // namespace propagation
}  // namespace NCPA

