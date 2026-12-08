/**
 * @file NCPA/atmosphere/ScalarProperty.hpp
 * @author Claus Hetzer (claus@olemiss.edu), National Center for Physical Acoustics, the University of Mississippi
 * @date December 4, 2026
 * @version 1.0.0
 * @brief 0-D (scalar) atmospheric property with units.
 *
 * Represents a spatially constant atmospheric quantity (such as reference
 * ground elevation `Z0` or gas constant) with associated units. All first and
 * second derivatives evaluate to `0.0`.
 *
 * @code{.cpp}
 * #include "NCPA/atmosphere/ScalarProperty.hpp"
 *
 * NCPA::atmos::ScalarProperty z0( 150.0, "m" );
 * z0.convert_units( "km" );
 * double km = z0.eval_f( nullptr, 0 );  // 0.15
 * @endcode
 */
#pragma once

#include "NCPA/atmosphere/AtmosphericPropertyBase.hpp"
#include "NCPA/atmosphere/declarations.hpp"
#include "NCPA/units.hpp"

#include <cstddef>
#include <memory>
#include <stdexcept>
#include <string_view>

namespace NCPA {
    namespace atmos {

        /**
         * @brief 0-D (spatially constant) atmospheric property with physical
         *        units.
         *
         * Stores a single `scalar_units_t` value. Evaluates to the stored
         * scalar for 0-D coordinate queries and returns `0.0` for all first
         * and second derivatives.
         */
        class ScalarProperty : public AtmosphericPropertyBase {
            public:
                /// @brief Default constructor creating a zero-valued unitless scalar.
                ScalarProperty() = default;

                /**
                 * @brief Constructs a scalar property from a `scalar_units_t`.
                 * @param value Scalar value with units.
                 */
                explicit ScalarProperty( scalar_units_t value ) :
                    _value( std::move( value ) ) {}

                /**
                 * @brief Constructs a scalar property from a numeric value and
                 *        unit pointer.
                 * @param value Numeric value.
                 * @param u Pointer to the physical `Unit`.
                 */
                ScalarProperty( double value, const NCPA::units::Unit *u ) :
                    _value( value, u ) {}

                /**
                 * @brief Constructs a scalar property from a numeric value and
                 *        unit reference.
                 * @param value Numeric value.
                 * @param u Reference to the physical `Unit`.
                 */
                ScalarProperty( double value, const NCPA::units::Unit& u ) :
                    _value( value, u ) {}

                /**
                 * @brief Constructs a scalar property from a numeric value and
                 *        unit string.
                 * @param value Numeric value.
                 * @param u Unit string specification (e.g., `"m"`, `"km"`).
                 */
                ScalarProperty( double value, std::string_view u ) :
                    _value( value, u ) {}

                /**
                 * @brief Creates a deep copy of this scalar property.
                 * @return Owning pointer to the cloned `ScalarProperty`.
                 */
                std::unique_ptr<AtmosphericPropertyBase> clone()
                    const override {
                    return std::make_unique<ScalarProperty>( *this );
                }

                /**
                 * @brief Returns the dimensionality (`0` for scalar properties).
                 * @return Always `0`.
                 */
                size_t dimensions() const override { return 0; }

                /**
                 * @brief Returns the physical units of the stored scalar.
                 * @return Pointer to the value `Unit`, or `nullptr` if unitless.
                 */
                units_ptr_t get_units() const override {
                    return _value.get_units();
                }

                /**
                 * @brief Converts the stored scalar in-place to @p new_units.
                 * @param new_units Target value units.
                 */
                void convert_units(
                    const NCPA::units::Unit& new_units ) override {
                    _value.convert_units( new_units );
                }

                /**
                 * @brief Always throws because a 0-D scalar has no axes.
                 * @return Never returns.
                 * @throws std::out_of_range Always thrown.
                 */
                units_ptr_t get_axis_units( size_t /*dim*/ ) const override {
                    throw std::out_of_range(
                        "ScalarProperty has no coordinate axes" );
                }

                /**
                 * @brief Always throws because a 0-D scalar has no axes.
                 * @throws std::out_of_range Always thrown.
                 */
                void convert_axis_units(
                    size_t /*dim*/,
                    const NCPA::units::Unit& /*new_units*/ ) override {
                    throw std::out_of_range(
                        "ScalarProperty has no coordinate axes" );
                }

                /**
                 * @brief Returns the stored scalar value.
                 * @param ncoords Coordinate count (must be `0`).
                 * @return Scalar value in its current units.
                 * @throws std::invalid_argument If @p ncoords is non-zero.
                 */
                double eval_f( const double * /*coords*/,
                               size_t ncoords ) const override {
                    _validate_coord_count( ncoords );
                    return _value.get();
                }

                /**
                 * @brief Returns `0.0` (first derivative of a constant).
                 * @param ncoords Coordinate count (must be `0`).
                 * @return Always `0.0`.
                 * @throws std::invalid_argument If @p ncoords is non-zero.
                 */
                double eval_df( const double * /*coords*/, size_t ncoords,
                                size_t /*wrt*/ ) const override {
                    _validate_coord_count( ncoords );
                    return 0.0;
                }

                /**
                 * @brief Returns `0.0` (second derivative of a constant).
                 * @param ncoords Coordinate count (must be `0`).
                 * @return Always `0.0`.
                 * @throws std::invalid_argument If @p ncoords is non-zero.
                 */
                double eval_ddf( const double * /*coords*/, size_t ncoords,
                                 size_t /*wrt1*/,
                                 size_t /*wrt2*/ ) const override {
                    _validate_coord_count( ncoords );
                    return 0.0;
                }

                /**
                 * @brief Always returns `true` since a scalar is spatially constant.
                 * @return Always `true`.
                 */
                bool same( const double * /*coords1*/,
                           const double * /*coords2*/,
                           size_t /*ncoords*/ ) const override {
                    return true;
                }

                /**
                 * @brief Returns a const reference to the underlying
                 *        `scalar_units_t`.
                 * @return Const reference to the stored scalar with units.
                 */
                const scalar_units_t& value() const noexcept { return _value; }

                /**
                 * @brief Returns a mutable reference to the underlying
                 *        `scalar_units_t`.
                 * @return Mutable reference to the stored scalar with units.
                 */
                scalar_units_t& value() noexcept { return _value; }

            private:
                scalar_units_t _value;
        };

    }  // namespace atmos
}  // namespace NCPA
