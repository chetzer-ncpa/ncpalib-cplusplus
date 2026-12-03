/**
 * @file ScalarProperty.hpp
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

        class ScalarProperty : public AtmosphericPropertyBase {
            public:
                ScalarProperty() = default;

                explicit ScalarProperty( scalar_units_t value ) :
                    _value( std::move( value ) ) {}

                ScalarProperty( double value, const NCPA::units::Unit *u ) :
                    _value( value, u ) {}

                ScalarProperty( double value, const NCPA::units::Unit& u ) :
                    _value( value, u ) {}

                ScalarProperty( double value, std::string_view u ) :
                    _value( value, u ) {}

                std::unique_ptr<AtmosphericPropertyBase> clone()
                    const override {
                    return std::make_unique<ScalarProperty>( *this );
                }

                size_t dimensions() const override { return 0; }

                units_ptr_t get_units() const override {
                    return _value.get_units();
                }

                void convert_units(
                    const NCPA::units::Unit& new_units ) override {
                    _value.convert_units( new_units );
                }

                units_ptr_t get_axis_units( size_t /*dim*/ ) const override {
                    throw std::out_of_range(
                        "ScalarProperty has no coordinate axes" );
                }

                void convert_axis_units(
                    size_t /*dim*/,
                    const NCPA::units::Unit& /*new_units*/ ) override {
                    throw std::out_of_range(
                        "ScalarProperty has no coordinate axes" );
                }

                double eval_f( const double * /*coords*/,
                               size_t ncoords ) const override {
                    _validate_coord_count( ncoords );
                    return _value.get();
                }

                double eval_df( const double * /*coords*/, size_t ncoords,
                                size_t /*wrt*/ ) const override {
                    _validate_coord_count( ncoords );
                    return 0.0;
                }

                double eval_ddf( const double * /*coords*/, size_t ncoords,
                                 size_t /*wrt1*/,
                                 size_t /*wrt2*/ ) const override {
                    _validate_coord_count( ncoords );
                    return 0.0;
                }

                bool same( const double * /*coords1*/,
                           const double * /*coords2*/,
                           size_t /*ncoords*/ ) const override {
                    return true;
                }

                const scalar_units_t& value() const noexcept { return _value; }

                scalar_units_t& value() noexcept { return _value; }

            private:
                scalar_units_t _value;
        };

    }  // namespace atmos
}  // namespace NCPA
