/**
 * @file NCPA/propagation/generic_starter.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 15, 2026
 * @brief Polymorphic base class for parabolic equation starter fields.
 *
 * Defines `NCPA::propagation::generic_starter`, the cloneable base engine
 * wrapped by `NCPA::propagation::ParabolicEquationStarter` for representing
 * initial complex pressure fields across altitude and optional azimuth slices.
 *
 * @code{.cpp}
 * #include "NCPA/propagation/gaussian_starter.hpp"
 *
 * NCPA::propagation::gaussian_starter gs;
 * gs.build( NCPA::propagation::starter_t::GAUSSIAN_WIDE1, z, 0.0, k0 );
 * const auto& field = gs.vector();
 * @endcode
 */
#pragma once

#include "NCPA/cloneable.hpp"
#include "NCPA/linearalgebra.hpp"
#include "NCPA/propagation/declarations.hpp"

#include <complex>
#include <vector>

namespace NCPA {
    namespace propagation {

        /**
         * @brief Polymorphic base engine representing a parabolic equation
         *        initial wave field (starter).
         *
         * Stores the flattened complex starter field values along with the
         * altitude grid, number of azimuth slices, and `starter_t` identifier.
         * Concrete starter implementations (such as `gaussian_starter`) inherit
         * from `NCPA::Cloneable<Derived, generic_starter>`.
         */
        class generic_starter : public ConcreteCloneBase<generic_starter> {
            public:
                /// @brief Complex scalar element type of the starter field.
                using value_type = std::complex<double>;

                /// @brief Virtual destructor.
                virtual ~generic_starter() = default;

                /**
                 * @brief Returns the number of azimuth slices stored in this
                 *        starter (or `0` if the altitude grid is empty).
                 * @return Number of azimuth slices.
                 */
                virtual size_t ntheta() const {
                    return ( _z.empty() ? 0 : _ntheta );
                }

                /**
                 * @brief Returns the number of altitude grid points per slice.
                 * @return Altitude grid length.
                 */
                virtual size_t nz() const { return _z.size(); }

                /**
                 * @brief Returns the `starter_t` kind of this starter.
                 * @return Starter type enumeration value.
                 */
                virtual starter_t type() const { return _type; }

                /**
                 * @brief Returns a const reference to the underlying complex
                 *        starter field vector.
                 * @return Const reference to the flattened starter values.
                 */
                virtual const std::vector<std::complex<double>>& vector()
                    const {
                    return _starter;
                }

                /**
                 * @brief Returns a non-owning `NCPA::linear::Vector` view over
                 *        the underlying starter field vector.
                 * @return Mutable linear-algebra vector view of the starter
                 *         values.
                 */
                virtual NCPA::linear::Vector<value_type> linear_vector() {
                    return NCPA::linear::Vector<value_type>::view( _starter );
                }

            protected:
                /// @brief Flattened complex starter field values.
                std::vector<std::complex<double>> _starter;
                /// @brief Starter algorithm/flavor identifier.
                starter_t _type = starter_t::INVALID;
                /// @brief Altitude grid coordinates for each slice.
                std::vector<double> _z;
                /// @brief Number of azimuth slices represented in `_starter`.
                size_t _ntheta = 1;
        };

    }  // namespace propagation
}  // namespace NCPA

