#include "NCPA/atmosphere.hpp"
#include "NCPA/configuration.hpp"
#include "NCPA/gtest.hpp"
#include "NCPA/propagation.hpp"
#include "NCPA/units.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <complex>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <variant>
#include <vector>

using namespace NCPA::propagation;

namespace {

    // Concrete 2-D PE model using NCPA::Cloneable over ParabolicEquationModel<2>
    class MockPE2D
        : public NCPA::Cloneable<MockPE2D, ParabolicEquationModel<2>> {
        public:
            MockPE2D() {
                this->add_parameter(
                    NCPA::config::Parameter( "frequency", 1.0 )
                        .set_description( "Acoustic frequency (Hz)" )
                        .add_validation(
                            NCPA::config::validators::greater_than( 0.0 ) ) );
                this->add_parameter(
                    NCPA::config::Parameter( "max_range", 30.0,
                                             NCPA::units::KILOMETERS )
                        .set_description( "Maximum propagation range" ) );
            }

            size_t setup_count = 0;
            size_t run_count   = 0;

        protected:
            void _setup() override {
                _require_atmosphere();
                ++setup_count;
            }

            void _run() override {
                ++run_count;
                const double freq
                    = this->get_parameter<double>( "frequency" );
                this->_field_grid.axis_labels = { "r", "z" };
                this->_field_grid.axes[ 0 ]
                    = NCPA::units::WithUnits<std::vector<double>>(
                        { 10.0, 20.0, 30.0 }, NCPA::units::KILOMETERS );
                this->_field_grid.axes[ 1 ]
                    = NCPA::units::WithUnits<std::vector<double>>(
                        { 0.0, 500.0, 1000.0, 1500.0 }, NCPA::units::METERS );
                this->_field_grid.values.set_units( NCPA::units::PASCALS );
                this->_field_grid.values.get().resize( 3, 4 );
                for (size_t ir = 0; ir < 3; ++ir) {
                    for (size_t iz = 0; iz < 4; ++iz) {
                        // Deterministic complex pressure value: (freq * (ir+1)) + i*(iz+1)
                        this->_field_grid.values.get().at( ir, iz )
                            = std::complex<double>(
                                freq * static_cast<double>( ir + 1 ),
                                static_cast<double>( iz + 1 ) );
                    }
                }
            }
    };

    // Concrete 3-D PE model using NCPA::Cloneable over ParabolicEquationModel<3>
    class MockPE3D
        : public NCPA::Cloneable<MockPE3D, ParabolicEquationModel<3>> {
        public:
            MockPE3D() = default;

        protected:
            void _setup() override {}

            void _run() override {
                this->_field_grid.axis_labels = { "x", "y", "z" };
                this->_field_grid.axes[ 0 ]
                    = NCPA::units::WithUnits<std::vector<double>>(
                        { 0.0, 10.0 }, NCPA::units::KILOMETERS );
                this->_field_grid.axes[ 1 ]
                    = NCPA::units::WithUnits<std::vector<double>>(
                        { -5.0, 0.0, 5.0 }, NCPA::units::KILOMETERS );
                this->_field_grid.axes[ 2 ]
                    = NCPA::units::WithUnits<std::vector<double>>(
                        { 0.0, 1000.0, 2000.0, 3000.0 }, NCPA::units::METERS );
                this->_field_grid.values.set_units( NCPA::units::PASCALS );
                this->_field_grid.values.get().resize( 2, 3, 4 );
                for (size_t ix = 0; ix < 2; ++ix) {
                    for (size_t iy = 0; iy < 3; ++iy) {
                        for (size_t iz = 0; iz < 4; ++iz) {
                            this->_field_grid.values.get().at( ix, iy, iz )
                                = std::complex<double>(
                                    static_cast<double>( 100 * ix + 10 * iy
                                                         + iz ),
                                    0.0 );
                        }
                    }
                }
            }
    };

}  // namespace

TEST( NCPAPropagationTest, FieldGridValidationAndAxisLookup ) {
    FieldGrid<2, std::complex<double>> g;
    g.axis_labels = { "r", "z" };
    EXPECT_FALSE( g.validate() );
    EXPECT_THROW( g.require_valid(), std::invalid_argument );

    g.axes[ 0 ] = { { 1.0, 2.0 }, NCPA::units::KILOMETERS };
    g.axes[ 1 ] = { { 0.0, 500.0, 1000.0 }, NCPA::units::METERS };
    g.values.get().resize( 2, 2 );  // shape mismatch on axis 1
    EXPECT_FALSE( g.validate() );
    EXPECT_THROW( g.require_valid(), std::invalid_argument );

    g.values.get().resize( 2, 3 );
    EXPECT_TRUE( g.validate() );
    EXPECT_NO_THROW( g.require_valid() );
    EXPECT_EQ( g.dim( 0 ), 2u );
    EXPECT_EQ( g.dim( 1 ), 3u );
    EXPECT_THROW( (void)g.dim( 2 ), std::out_of_range );

    EXPECT_TRUE( g.has_axis( "r" ) );
    EXPECT_TRUE( g.has_axis( "z" ) );
    EXPECT_FALSE( g.has_axis( "az" ) );
    EXPECT_EQ( g.axis_index( "r" ), 0u );
    EXPECT_EQ( g.axis_index( "z" ), 1u );
    EXPECT_THROW( (void)g.axis_index( "az" ), std::out_of_range );
}

TEST( NCPAPropagationTest, FieldGrid2DSlicingWithUnitConversion ) {
    MockPE2D pe;
    NCPA::atmos::Atmosphere atm( { "z" } );
    pe.set_atmosphere( atm );
    pe.run();

    // 0 constant axes -> full 2-D grid
    auto full_var = pe.tloss( {} );
    ASSERT_TRUE( ( std::holds_alternative<FieldGrid<2, std::complex<double>>>(
        full_var ) ) );
    const auto& full
        = std::get<FieldGrid<2, std::complex<double>>>( full_var );
    EXPECT_EQ( full.dim( 0 ), 3u );
    EXPECT_EQ( full.dim( 1 ), 4u );

    // 1 constant axis ("z" = 1.0 km -> converted to 1000 m, index 2) -> 1-D grid along "r"
    auto slice_z = pe.tloss( { AxisValue( "z", 1.0, "km" ) } );
    ASSERT_TRUE( ( std::holds_alternative<FieldGrid<1, std::complex<double>>>(
        slice_z ) ) );
    const auto& tl_r = std::get<FieldGrid<1, std::complex<double>>>( slice_z );
    EXPECT_EQ( tl_r.axis_labels[ 0 ], "r" );
    EXPECT_EQ( tl_r.dim( 0 ), 3u );
    EXPECT_TRUE( tl_r.axes[ 0 ].get_units()->equals( NCPA::units::KILOMETERS ) );
    EXPECT_TRUE( tl_r.values.get_units()->equals( NCPA::units::PASCALS ) );
    EXPECT_DOUBLE_EQ( tl_r.values.get().at( 0 ).real(), 1.0 );
    EXPECT_DOUBLE_EQ( tl_r.values.get().at( 0 ).imag(), 3.0 );
    EXPECT_DOUBLE_EQ( tl_r.values.get().at( 2 ).real(), 3.0 );
    EXPECT_DOUBLE_EQ( tl_r.values.get().at( 2 ).imag(), 3.0 );

    // 2 constant axes -> 0-D scalar WithUnits<std::complex<double>>
    auto pt_var = pe.tloss(
        { AxisValue( "z", 500.0, "m" ), AxisValue( "r", 20000.0, "m" ) } );
    ASSERT_TRUE(
        std::holds_alternative<NCPA::units::WithUnits<std::complex<double>>>(
            pt_var ) );
    const auto& pt
        = std::get<NCPA::units::WithUnits<std::complex<double>>>( pt_var );
    EXPECT_TRUE( pt.get_units()->equals( NCPA::units::PASCALS ) );
    EXPECT_DOUBLE_EQ( pt.get().real(), 2.0 );
    EXPECT_DOUBLE_EQ( pt.get().imag(), 2.0 );

    // Error cases: duplicate axis, unknown axis, incompatible units
    EXPECT_THROW(
        (void)pe.tloss(
            { AxisValue( "z", 0.0, "m" ), AxisValue( "z", 500.0, "m" ) } ),
        std::invalid_argument );
    EXPECT_THROW( (void)pe.tloss( { AxisValue( "unknown", 0.0 ) } ),
                  std::out_of_range );
    EXPECT_THROW( (void)pe.tloss( { AxisValue( "z", 10.0, "s" ) } ),
                  NCPA::units::InvalidConversion );
}

TEST( NCPAPropagationTest, FieldGrid3DSlicingArbitraryAxisOrder ) {
    MockPE3D pe3;
    pe3.run();
    EXPECT_EQ( pe3.dimensions(), 3u );

    // Fix 1 axis ("y" = 0 km, index 1) -> 2-D grid over ("x", "z")
    auto s2 = pe3.tloss( { AxisValue( "y", 0.0, "km" ) } );
    ASSERT_TRUE( ( std::holds_alternative<FieldGrid<2, std::complex<double>>>(
        s2 ) ) );
    const auto& g2 = std::get<FieldGrid<2, std::complex<double>>>( s2 );
    EXPECT_EQ( g2.axis_labels[ 0 ], "x" );
    EXPECT_EQ( g2.axis_labels[ 1 ], "z" );
    EXPECT_EQ( g2.dim( 0 ), 2u );
    EXPECT_EQ( g2.dim( 1 ), 4u );
    EXPECT_DOUBLE_EQ( g2.values.get().at( 1, 3 ).real(), 113.0 );

    // Fix 2 axes ("z" = 2 km -> index 2, "x" = 10 km -> index 1) -> 1-D grid over "y"
    auto s1 = pe3.tloss(
        { AxisValue( "z", 2.0, "km" ), AxisValue( "x", 10.0, "km" ) } );
    ASSERT_TRUE( ( std::holds_alternative<FieldGrid<1, std::complex<double>>>(
        s1 ) ) );
    const auto& g1 = std::get<FieldGrid<1, std::complex<double>>>( s1 );
    EXPECT_EQ( g1.axis_labels[ 0 ], "y" );
    EXPECT_EQ( g1.dim( 0 ), 3u );
    EXPECT_DOUBLE_EQ( g1.values.get().at( 0 ).real(), 102.0 );
    EXPECT_DOUBLE_EQ( g1.values.get().at( 2 ).real(), 122.0 );

    // Fix all 3 axes -> 0-D scalar
    auto s0 = pe3.tloss( { AxisValue( "z", 3000.0, "m" ),
                           AxisValue( "y", 5.0, "km" ),
                           AxisValue( "x", 10.0, "km" ) } );
    ASSERT_TRUE(
        std::holds_alternative<NCPA::units::WithUnits<std::complex<double>>>(
            s0 ) );
    EXPECT_DOUBLE_EQ(
        std::get<NCPA::units::WithUnits<std::complex<double>>>( s0 )
            .get()
            .real(),
        123.0 );
}

TEST( NCPAPropagationTest, ComplexFieldConversionHelpers ) {
    FieldGrid<1, std::complex<double>> g;
    g.axis_labels = { "r" };
    g.axes[ 0 ]   = { { 1.0, 2.0, 3.0 }, NCPA::units::KILOMETERS };
    g.values.set_units( NCPA::units::PASCALS );
    g.values.get().resize( 3 );
    g.values.get().at( 0 ) = std::complex<double>( 3.0, 4.0 );    // |v| = 5
    g.values.get().at( 1 ) = std::complex<double>( 0.0, 10.0 );   // |v| = 10, arg = pi/2
    g.values.get().at( 2 ) = std::complex<double>( 0.0, 0.0 );    // |v| = 0 -> floor

    auto mag = magnitude( g );
    EXPECT_DOUBLE_EQ( mag.values.get().at( 0 ), 5.0 );
    EXPECT_DOUBLE_EQ( mag.values.get().at( 1 ), 10.0 );
    EXPECT_DOUBLE_EQ( mag.values.get().at( 2 ), 0.0 );
    EXPECT_TRUE( mag.values.get_units()->equals( NCPA::units::PASCALS ) );

    auto db = to_db( g, 1.0, -250.0 );
    EXPECT_NEAR( db.values.get().at( 0 ), 20.0 * std::log10( 5.0 ), 1e-12 );
    EXPECT_NEAR( db.values.get().at( 1 ), 20.0, 1e-12 );
    EXPECT_DOUBLE_EQ( db.values.get().at( 2 ), -250.0 );
    EXPECT_THROW( (void)to_db( g, 0.0 ), std::invalid_argument );

    auto ph = phase( g );
    EXPECT_TRUE( ph.values.get_units()->equals( NCPA::units::RADIANS ) );
    EXPECT_NEAR( ph.values.get().at( 1 ), NCPA::constants::pi_v<double> / 2.0,
                 1e-12 );
}

TEST( NCPAPropagationTest, LifecycleValidationAtmosphereAndCloning ) {
    static_assert( std::is_base_of_v<NCPA::CloneBase<PropagationModel>,
                                     PropagationModel> );
    static_assert( NCPA::can_clone_to_v<MockPE2D, PropagationModel> );
    static_assert( NCPA::can_clone_to_v<MockPE3D, PropagationModel> );

    MockPE2D pe;
    EXPECT_FALSE( pe.has_atmosphere() );
    EXPECT_FALSE( pe.is_setup() );
    EXPECT_FALSE( pe.has_results() );
    EXPECT_THROW( (void)pe.atmosphere(), std::logic_error );
    EXPECT_THROW( (void)pe.field(), std::logic_error );
    EXPECT_THROW( (void)pe.tloss(), std::logic_error );
    EXPECT_THROW( (void)pe.tloss_db(), std::logic_error );

    // setup() fails without atmosphere
    EXPECT_THROW( pe.setup(), std::logic_error );

    // Attach atmosphere and test parameter validation failure
    NCPA::atmos::Atmosphere atm( { "z" } );
    pe.set_atmosphere( atm );
    EXPECT_TRUE( pe.has_atmosphere() );

    pe.set_parameter( "frequency", -5.0 );
    EXPECT_THROW( pe.setup(), std::invalid_argument );

    // Valid configuration: run() auto-invokes setup()
    pe.set_parameter( "frequency", 2.0 );
    pe.run();
    EXPECT_TRUE( pe.is_setup() );
    EXPECT_TRUE( pe.has_results() );
    EXPECT_EQ( pe.setup_count, 1u );
    EXPECT_EQ( pe.run_count, 1u );

    // tloss_db() works on complex FieldPropagationModel
    auto db = pe.tloss_db();
    EXPECT_EQ( db.dim( 0 ), 3u );
    EXPECT_EQ( db.dim( 1 ), 4u );
    EXPECT_NEAR( db.values.get().at( 0, 0 ),
                 20.0 * std::log10( std::hypot( 2.0, 1.0 ) ), 1e-12 );

    // print_parameters writes configured values
    std::ostringstream oss;
    pe.print_parameters( oss );
    EXPECT_NE( oss.str().find( "frequency" ), std::string::npos );
    EXPECT_NE( oss.str().find( "max_range" ), std::string::npos );

    // Polymorphic clone() preserves parameters, atmosphere, and results;
    // default_clone() creates a fresh model
    model_ptr_t copy = pe.clone();
    ASSERT_NE( copy, nullptr );
    EXPECT_EQ( copy->dimensions(), 2u );
    EXPECT_TRUE( copy->has_atmosphere() );
    EXPECT_TRUE( copy->has_results() );
    EXPECT_DOUBLE_EQ( copy->get_parameter<double>( "frequency" ), 2.0 );

    model_ptr_t fresh = pe.default_clone();
    ASSERT_NE( fresh, nullptr );
    EXPECT_FALSE( fresh->has_atmosphere() );
    EXPECT_FALSE( fresh->is_setup() );
    EXPECT_FALSE( fresh->has_results() );
    EXPECT_DOUBLE_EQ( fresh->get_parameter<double>( "frequency" ), 1.0 );

    // set_atmosphere invalidates setup & results; reset() clears field
    pe.set_atmosphere( atm );
    EXPECT_FALSE( pe.is_setup() );
    EXPECT_FALSE( pe.has_results() );
    EXPECT_THROW( (void)pe.field(), std::logic_error );

    pe.run();
    EXPECT_TRUE( pe.has_results() );
    pe.reset();
    EXPECT_FALSE( pe.is_setup() );
    EXPECT_FALSE( pe.has_results() );
}
