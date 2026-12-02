#include "NCPA/configuration.hpp"
#include "NCPA/gtest.hpp"
#include "NCPA/strings.hpp"
#include "NCPA/units.hpp"

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <vector>

#include <gtest/gtest-spi.h>

using namespace testing;
using namespace std;
using namespace NCPA::config;

typedef double test_t;

#define _TEST_EQ_       EXPECT_DOUBLE_EQ
#define _TEST_ARRAY_EQ_ EXPECT_ARRAY_DOUBLE_EQ
#define _TEST_TITLE_    ConfigurationTest


enum class testenum { NO, YES, FIRST_ONLY };
enum class anotherenum { MAYBE, MAYBENOT };

class _TEST_TITLE_ : public ::testing::Test {
    protected:
        void SetUp() override {  // define stuff here
            dval     = 4.2;
            ivals    = { 1, -2, 3, -4, 5 };
            dvals    = { 1, -2, 3, -4, 5 };
            strvals  = { "1", "-2", "3", "-4", "5" };
            enumvals = { testenum::YES, testenum::FIRST_ONLY, testenum::NO };
            sparam.set<double>( dval ).set_tag( "sparam" );
            vparam.set<vector<int>>( ivals ).set_tag( "vparam" );
            sparam_u.set<double>( dval, "km" ).set_tag( "sparam_u" );
            vparam_u.set<vector<double>>( dvals, "m" ).set_tag( "vparam_u" );
            eparam.set( testenum::YES ).set_tag( "eparam" );
            evparam.set( enumvals ).set_tag( "evparam" );
        }  // void TearDown() override {}

        double dval;
        vector<int> ivals;
        vector<double> dvals;
        vector<string> strvals;
        vector<testenum> enumvals;
        Parameter sparam, vparam, param, sparam_u, vparam_u, eparam, evparam;
        Configuration config;
};

TEST_F( _TEST_TITLE_, DefaultConstructorDefaultsToFalse ) {
    EXPECT_FALSE( param.value<bool>() );
}

TEST_F( _TEST_TITLE_, DefaultConstructorHasNoTag ) {
    EXPECT_TRUE( param.tag().empty() );
}

TEST_F( _TEST_TITLE_, DoubleValueConverts ) {
    EXPECT_DOUBLE_EQ( sparam.as<double>(), dval );
    EXPECT_EQ( sparam.as<int>(), static_cast<int>( dval ) );
    EXPECT_EQ( sparam.as<string>(), "4.2" );
    EXPECT_EQ( sparam.as<size_t>(), 4 );
    EXPECT_TRUE( sparam.as<bool>() );
}

TEST_F( _TEST_TITLE_, DoubleVectorValueConverts ) {
    for (size_t i = 0; i < dvals.size(); ++i) {
        EXPECT_DOUBLE_EQ( vparam.as<vector<double>>().at( i ), dvals.at( i ) );
        EXPECT_EQ( vparam.as<vector<int>>().at( i ), ivals.at( i ) );
        EXPECT_EQ( vparam.as<vector<string>>().at( i ), strvals.at( i ) );
        EXPECT_TRUE( vparam.as<vector<bool>>().at( i ) );
    }
}

TEST_F( _TEST_TITLE_, EnumParameterWorks ) {
    EXPECT_EQ( eparam.as<testenum>(), testenum::YES );
}

TEST_F( _TEST_TITLE_, EnumVectorWorks ) {
    for (size_t i = 0; i < enumvals.size(); ++i) {
        EXPECT_EQ( evparam.as<vector<testenum>>().at( i ), enumvals.at( i ) );
    }
}

TEST_F( _TEST_TITLE_, TagsWork ) {
    EXPECT_EQ( vparam.tag(), "vparam" );
    EXPECT_EQ( sparam.tag(), "sparam" );
    EXPECT_EQ( eparam.tag(), "eparam" );
    EXPECT_EQ( evparam.tag(), "evparam" );
    EXPECT_EQ( vparam_u.tag(), "vparam_u" );
}

TEST_F( _TEST_TITLE_, HasUnitsIsCorrect ) {
    EXPECT_TRUE( sparam.supports_units() );
    EXPECT_FALSE( sparam.has_units() );
    EXPECT_FALSE( eparam.supports_units() );
    EXPECT_FALSE( eparam.has_units() );
}

TEST_F( _TEST_TITLE_, AsWithUnitsWorksCorrectly ) {
    ASSERT_TRUE( sparam_u.has_units() );
    auto wu = sparam_u.as_with_units<double>();
    EXPECT_DOUBLE_EQ( wu.get(), dval );
    EXPECT_TRUE( wu.get_units()->equals( NCPA::units::KILOMETERS ) );
}

TEST_F( _TEST_TITLE_, ScalarUnitsConvertCorrectly ) {
    ASSERT_TRUE( sparam_u.has_units() );
    ASSERT_TRUE( sparam_u.units()->equals( NCPA::units::KILOMETERS ) );
    sparam_u.convert_units( NCPA::units::METERS );
    EXPECT_DOUBLE_EQ( sparam_u.as<double>(), dval * 1000.0 );
}

TEST_F( _TEST_TITLE_, VectorUnitsConvertCorrectly ) {
    ASSERT_TRUE( vparam_u.has_units() );
    ASSERT_TRUE( vparam_u.units()->equals( NCPA::units::METERS ) );
    vparam_u.convert_units( NCPA::units::KILOMETERS );
    for (auto i = 0; i < dvals.size(); ++i) {
        EXPECT_DOUBLE_EQ( vparam_u.as<vector<double>>().at( i ),
                          dvals.at( i ) * 0.001 );
    }
}

TEST_F( _TEST_TITLE_, ConfigurationAcceptsParameters ) {
    config.set( "sparam", sparam );
    EXPECT_DOUBLE_EQ( config.get<double>( "sparam" ), dval );
}

TEST_F( _TEST_TITLE_, ConfigurationCreatesNewParameters ) {
    config.set( "sparam1", 3.444 );
    EXPECT_DOUBLE_EQ( config.get<double>( "sparam1" ), 3.444 );
}

TEST_F( _TEST_TITLE_, ConfigurationGetsNameFromParameter ) {
    config.set( sparam );
    EXPECT_DOUBLE_EQ( config.get<double>("sparam"), dval );
}

TEST_F( _TEST_TITLE_, ConfigurationThrowsOnAnonymousParameters ) {
    EXPECT_NO_THROW( config.set( sparam ) );
    sparam.set_tag("");
    EXPECT_ANY_THROW( {config.set( sparam );} );
}

// TEST_F( _TEST_TITLE_, StringParameterReturnsExpectedOutputs ) {
//     EXPECT_TRUE( sparam->as_string() == "3.5" );
//     EXPECT_EQ( sparam->as_int(), 3 );
//     EXPECT_FALSE( sparam->as_bool() );
//     EXPECT_NEAR( sparam->as_double(), 3.5, 1e-12 );
// }

// TEST_F( _TEST_TITLE_, IntegerParameterReturnsExpectedOutputs ) {
//     EXPECT_TRUE( iparam->as_string() == "4" );
//     EXPECT_EQ( iparam->as_int(), 4 );
//     EXPECT_TRUE( iparam->as_bool() );
//     EXPECT_NEAR( iparam->as_double(), 4.0, 1e-12 );
// }

// TEST_F( _TEST_TITLE_, DoubleParameterReturnsExpectedOutputs ) {
//     EXPECT_TRUE( dparam->as_string() == "3.5" );
//     EXPECT_EQ( dparam->as_int(), 3 );
//     EXPECT_TRUE( dparam->as_bool() );
//     EXPECT_NEAR( dparam->as_double(), 3.5, 1e-12 );
// }

// TEST_F( _TEST_TITLE_, BooleanParameterReturnsExpectedOutputs ) {
//     EXPECT_TRUE( bparam->as_string() == "false" );
//     EXPECT_EQ( bparam->as_int(), 0 );
//     EXPECT_FALSE( bparam->as_bool() );
//     EXPECT_NEAR( bparam->as_double(), 0.0, 1e-12 );
// }

// TEST_F( _TEST_TITLE_, IntegerParameterAllowsTests ) {
//     EXPECT_TRUE( iparam->passed() );
//     EXPECT_FALSE( iparam->failed() );
//     iparam->add_test( is_nonzero<int>() );
//     EXPECT_TRUE( iparam->passed() );
//     EXPECT_FALSE( iparam->failed() );
//     iparam->add_test( is_positive<int>() );
//     EXPECT_TRUE( iparam->passed() );
//     EXPECT_FALSE( iparam->failed() );
//     iparam->add_test( is_greater_than<int>( 5 ) );
//     EXPECT_TRUE( iparam->failed() );
//     EXPECT_FALSE( iparam->passed() );
// }

// TEST_F( _TEST_TITLE_, ScalarParameterWithUnitsConstructor1Works ) {
//     param_ptr_t suparam( new ScalarParameterWithUnits<double>() );
//     EXPECT_DOUBLE_EQ( suparam->as_double(), 0.0 );
//     EXPECT_TRUE( suparam->get_units() == nullptr );
// }

// TEST_F( _TEST_TITLE_, ScalarParameterWithUnitsConstructor2Works ) {
//     param_ptr_t suparam(
//         new ScalarParameterWithUnits<double>( "suparam", 2.5 ) );
//     EXPECT_DOUBLE_EQ( suparam->as_double(), 2.5 );
//     EXPECT_TRUE( suparam->get_units() == nullptr );
// }

// TEST_F( _TEST_TITLE_, ScalarParameterWithUnitsConstructor3Works ) {
//     param_ptr_t suparam(
//         new ScalarParameterWithUnits<double>( "suparam", 2.5, &KILOMETERS )
//         );
//     EXPECT_FALSE( suparam->get_units() == nullptr );
//     EXPECT_DOUBLE_EQ( suparam->as_double(), 2.5 );
//     EXPECT_DOUBLE_EQ( suparam->convert_units( &METERS ).as_double(), 2500.0
//     );
// }

// TEST_F( _TEST_TITLE_, ScalarParameterWithUnitsConstructor4Works ) {
//     ScalarWithUnits<double> su( 2.5, &KILOMETERS );
//     param_ptr_t suparam(
//         new ScalarParameterWithUnits<double>( "suparam", su ) );
//     EXPECT_FALSE( suparam->get_units() == nullptr );
//     EXPECT_DOUBLE_EQ( suparam->as_double(), 2.5 );
//     EXPECT_DOUBLE_EQ( suparam->convert_units( &METERS ).as_double(), 2500.0
//     );
// }

// TEST_F( _TEST_TITLE_, ScalarParameterWithUnitsConstructor5Works ) {
//     VectorWithUnits<double> su( std::vector<double> { 2.5 }, &KILOMETERS );
//     param_ptr_t suparam(
//         new ScalarParameterWithUnits<double>( "suparam", su ) );
//     EXPECT_FALSE( suparam->get_units() == nullptr );
//     EXPECT_DOUBLE_EQ( suparam->as_double(), 2.5 );
//     EXPECT_DOUBLE_EQ( suparam->convert_units( &METERS ).as_double(), 2500.0
//     );
// }

// TEST_F( _TEST_TITLE_, ScalarParameterWithUnitsCloneWorks ) {
//     param_ptr_t suparam(
//         new ScalarParameterWithUnits<double>( "suparam", 2.5, &KILOMETERS )
//         );
//     param_ptr_t suparam2( suparam->clone() );
//     EXPECT_FALSE( suparam2->get_units() == nullptr );
//     EXPECT_DOUBLE_EQ( suparam2->as_double(), 2.5 );
//     EXPECT_DOUBLE_EQ( suparam2->convert_units( &METERS ).as_double(), 2500.0
//     );
// }

// TEST_F( _TEST_TITLE_, ScalarParameterWithUnitsHasUnitsWorks ) {
//     param_ptr_t suparam(
//         new ScalarParameterWithUnits<double>( "suparam", 2.5 ) );
//     EXPECT_FALSE( suparam->has_units() );
//     param_ptr_t suparam2(
//         new ScalarParameterWithUnits<double>( "suparam", 2.5, &KILOMETERS )
//         );
//     EXPECT_TRUE( suparam2->has_units() );
// }

// TEST_F( _TEST_TITLE_, ScalarParameterWithUnitsSetUnitsWorks ) {
//     param_ptr_t suparam(
//         new ScalarParameterWithUnits<double>( "suparam", 2.5 ) );
//     EXPECT_FALSE( suparam->has_units() );
//     suparam->set_units( &KILOMETERS );
//     EXPECT_TRUE( suparam->has_units() );
// }

// TEST_F( _TEST_TITLE_, ScalarParameterWithUnitsConvertUnitsWorks ) {
//     param_ptr_t suparam(
//         new ScalarParameterWithUnits<double>( "suparam", 2.5, &KILOMETERS )
//         );
//     EXPECT_DOUBLE_EQ( suparam->convert_units( &METERS ).as_double(), 2500.0
//     ); EXPECT_DOUBLE_EQ( suparam->convert_units( "mm" ).as_double(),
//     2500000.0 );
// }

// TEST_F( _TEST_TITLE_, VectorParameterWithUnitsConstructor1Works ) {
//     param_ptr_t suparam( new VectorParameterWithUnits<double>( "suparam" )
//     ); EXPECT_DOUBLE_EQ( suparam->as_double(), 0.0 ); EXPECT_TRUE(
//     suparam->get_units() == nullptr );
// }

// TEST_F( _TEST_TITLE_, VectorParameterWithUnitsConstructor2Works ) {
//     param_ptr_t suparam(
//         new VectorParameterWithUnits<double>( "suparam", 2.5 ) );
//     EXPECT_DOUBLE_EQ( suparam->as_double(), 2.5 );
//     EXPECT_TRUE( suparam->get_units() == nullptr );
// }

// TEST_F( _TEST_TITLE_, VectorParameterWithUnitsConstructor3Works ) {
//     param_ptr_t suparam(
//         new VectorParameterWithUnits<double>( "suparam", 2.5, &KILOMETERS )
//         );
//     EXPECT_DOUBLE_EQ( suparam->as_double(), 2.5 );
//     EXPECT_DOUBLE_EQ( suparam->convert_units( &METERS ).as_double(), 2500.0
//     );
// }

// TEST_F( _TEST_TITLE_, VectorParameterWithUnitsConstructor4Works ) {
//     VectorWithUnits<double> su( std::vector<double> { 2.5, 3.5, 4.5 },
//                                 &KILOMETERS );
//     param_ptr_t suparam(
//         new VectorParameterWithUnits<double>( "suparam", su ) );
//     ASSERT_EQ( suparam->size(), 3 );
//     EXPECT_DOUBLE_EQ( suparam->as_double( 0 ), 2.5 );
//     EXPECT_DOUBLE_EQ( suparam->as_double( 1 ), 3.5 );
//     EXPECT_DOUBLE_EQ( suparam->as_double( 2 ), 4.5 );
//     EXPECT_DOUBLE_EQ( suparam->convert_units( &METERS ).as_double( 0 ),
//                       2500.0 );
//     EXPECT_DOUBLE_EQ( suparam->convert_units( &METERS ).as_double( 1 ),
//                       3500.0 );
//     EXPECT_DOUBLE_EQ( suparam->convert_units( &METERS ).as_double( 2 ),
//                       4500.0 );
// }

// TEST_F( _TEST_TITLE_, VectorParameterWithUnitsCloneWorks ) {
//     param_ptr_t suparam(
//         new VectorParameterWithUnits<double>( "suparam", 2.5, &KILOMETERS )
//         );
//     param_ptr_t suparam2( suparam->clone() );
//     EXPECT_DOUBLE_EQ( suparam2->as_double(), 2.5 );
//     EXPECT_DOUBLE_EQ( suparam2->convert_units( &METERS ).as_double(), 2500.0
//     );
// }

// TEST_F( _TEST_TITLE_, VectorParameterWithUnitsHasUnitsWorks ) {
//     param_ptr_t suparam(
//         new VectorParameterWithUnits<double>( "suparam", 2.5 ) );
//     EXPECT_FALSE( suparam->has_units() );
//     param_ptr_t suparam2(
//         new ScalarParameterWithUnits<double>( "suparam", 2.5, &KILOMETERS )
//         );
//     EXPECT_TRUE( suparam2->has_units() );
// }

// TEST_F( _TEST_TITLE_, VectorParameterWithUnitsSetUnitsWorks ) {
//     param_ptr_t suparam(
//         new VectorParameterWithUnits<double>( "suparam", 2.5 ) );
//     EXPECT_FALSE( suparam->has_units() );
//     suparam->set_units( &KILOMETERS );
//     EXPECT_TRUE( suparam->has_units() );
// }

// TEST_F( _TEST_TITLE_, VectorParameterWithUnitsConvertUnitsWorks ) {
//     param_ptr_t suparam(
//         new VectorParameterWithUnits<double>( "suparam", 2.5, &KILOMETERS )
//         );
//     EXPECT_DOUBLE_EQ( suparam->convert_units( &METERS ).as_double(), 2500.0
//     ); EXPECT_DOUBLE_EQ( suparam->convert_units( "mm" ).as_double(),
//     2500000.0 );
// }

// TEST_F( _TEST_TITLE_, ParameterScalarMethodWorksForDouble ) {
//     param_ptr_t ptr = Parameter::scalar<double>( "suparam" );
//     EXPECT_EQ( ptr->size(), 1 );
//     EXPECT_DOUBLE_EQ( ptr->as_double(), 0.0 );
//     EXPECT_FALSE( ptr->has_units() );
// }

// TEST_F( _TEST_TITLE_, ParameterScalarMethodWorksForDoubleWithUnits ) {
//     param_ptr_t ptr = Parameter::scalar<double>( "suparam", &KILOMETERS );
//     EXPECT_EQ( ptr->size(), 1 );
//     EXPECT_DOUBLE_EQ( ptr->as_double(), 0.0 );
//     EXPECT_TRUE( ptr->has_units() );
// }

// TEST_F( _TEST_TITLE_, ParameterScalarMethodWorksForDoubleWithUnitsAndValue )
// {
//     param_ptr_t ptr = Parameter::scalar<double>( "suparam", 2.5, &KILOMETERS
//     ); EXPECT_EQ( ptr->size(), 1 ); EXPECT_DOUBLE_EQ( ptr->as_double(), 2.5
//     ); EXPECT_TRUE( ptr->has_units() );
// }

// TEST_F( _TEST_TITLE_, ParameterVectorMethodWorksForDouble ) {
//     param_ptr_t ptr = Parameter::vector<double>( "suparam" );
//     EXPECT_DOUBLE_EQ( ptr->as_double(), 0.0 );
//     EXPECT_EQ( ptr->size(), 0 );
//     EXPECT_FALSE( ptr->has_units() );
// }

// TEST_F( _TEST_TITLE_, ParameterVectorMethodWorksForDoubleWithUnits ) {
//     param_ptr_t ptr = Parameter::vector<double>( "suparam", &KILOMETERS );
//     EXPECT_DOUBLE_EQ( ptr->as_double(), 0.0 );
//     EXPECT_EQ( ptr->size(), 0 );
//     EXPECT_TRUE( ptr->has_units() );
// }

// TEST_F( _TEST_TITLE_, ParameterVectorMethodWorksForDoubleWithUnitsAndValue )
// {
//     param_ptr_t ptr = Parameter::vector<double>( "suparam", 2.5, &KILOMETERS
//     ); EXPECT_DOUBLE_EQ( ptr->as_double(), 2.5 ); EXPECT_EQ( ptr->size(), 1
//     ); EXPECT_TRUE( ptr->has_units() );
// }

// TEST_F( _TEST_TITLE_, ParameterVectorMethodWorksForDoubleWithUnitsAndValues
// ) {
//     param_ptr_t ptr = Parameter::vector<double>( "suparam", { 2.5, 3.5, 4.5
//     },
//                                                  &KILOMETERS );
//     EXPECT_DOUBLE_EQ( ptr->as_double(), 2.5 );
//     EXPECT_DOUBLE_EQ( ptr->as_double( 0 ), 2.5 );
//     EXPECT_DOUBLE_EQ( ptr->as_double( 1 ), 3.5 );
//     EXPECT_DOUBLE_EQ( ptr->as_double( 2 ), 4.5 );
//     EXPECT_EQ( ptr->size(), 3 );
//     EXPECT_TRUE( ptr->has_units() );
//     EXPECT_DOUBLE_EQ( ptr->convert_units( &METERS ).as_double( 0 ), 2.5e3 );
//     EXPECT_DOUBLE_EQ( ptr->convert_units( &METERS ).as_double( 1 ), 3.5e3 );
//     EXPECT_DOUBLE_EQ( ptr->convert_units( &METERS ).as_double( 2 ), 4.5e3 );
// }

// TEST_F( _TEST_TITLE_, ConfigurableClassWorksAsExpected ) {
//     cvec1.push_back( 1.0 );
//     cvec1.push_back( 2.0 );
//     cvec1.add_parameter( DoubleParameter( "par1", 1.0 ) );
//     EXPECT_EQ( cvec1.get<int>( "par1" ), 1 );
//     DoubleParameter par2( "par2", 0.0 );
//     cvec1.add_parameter( par2 );
//     EXPECT_EQ( cvec1.get<int>( "par2" ), 0 );
// }

// TEST_F( _TEST_TITLE_, ConfigurableClassWorksWithEnum ) {
//     cvec1.add_parameter( ScalarParameter<testenum>( "write_atmosphere",
//                                                     testenum::FIRST_ONLY )
//                                                     );
//     cvec1.add_parameter( DoubleParameter( "par1", 1.0 ) );
//     cvec1.validate_parameters();
//     EXPECT_TRUE( cvec1.passed() );
//     Configurable<std::string> c;
//     c.add_parameter( ScalarParameter<testenum>( "write_atmosphere",
//                                                 testenum::FIRST_ONLY ) );
//     std::string key = "write_atmosphere";
//     testenum te     = c.get<testenum>( key );
//     EXPECT_TRUE( cvec1.get<testenum>( "write_atmosphere" )
//                  == testenum::FIRST_ONLY );
// }

// TEST_F( _TEST_TITLE_, ConfigurableClassCopiesParameters ) {
//     cvec1.add_parameter( ScalarParameter<testenum>( "write_atmosphere",
//                                                     testenum::FIRST_ONLY )
//                                                     );
//     cvec2.copy_parameters_from( cvec1 );
//     EXPECT_TRUE( cvec2.has_parameter( "write_atmosphere" ) );
//     EXPECT_TRUE( cvec2.get<testenum>( "write_atmosphere" )
//                  == testenum::FIRST_ONLY );
// }

// TEST_F( _TEST_TITLE_, ConfigurableClassHandlesScalarUnits ) {
//     cvec1.add_parameter(
//         Parameter::scalar<double>( "speed", 360.0, &METERS_PER_SECOND ) );
//     EXPECT_TRUE( cvec1.has_parameter( "speed" ) );
//     EXPECT_EQ( cvec1.parameter( "speed" ).size(), 1 );
//     EXPECT_DOUBLE_EQ( cvec1.get<double>( "speed" ), 360.0 );
//     EXPECT_DOUBLE_EQ(
//         cvec1.convert_parameter( "speed", &KILOMETERS_PER_SECOND
//         ).as_double(), 0.36 );
// }

// TEST_F( _TEST_TITLE_, ConfigurableClassHandlesVectorUnits ) {
//     cvec1.add_parameter( Parameter::vector<double>(
//         "length", { -5.0, 2.0, 8.3 }, &KILOMETERS ) );
//     EXPECT_TRUE( cvec1.has_parameter( "length" ) );
//     EXPECT_EQ( cvec1.parameter( "length" ).size(), 3 );
//     EXPECT_DOUBLE_EQ( cvec1.get<double>( "length" ), -5.0 );
//     EXPECT_DOUBLE_EQ( cvec1.convert_parameter( "length", &METERS
//     ).as_double(),
//                       -5000.0 );
// }

// // TEST_F( _TEST_TITLE_, MappingWorksCorrectly ) {
// //     cvec1.add_parameter( "par1", DoubleParameter( 1.0 ) );
// //     Mapping<double> *mapping = new ConfigurationMapping<double, double>(
// //         "par1", []( double d ) { return d; }, cvec1 );
// //     mapping->apply( 4.2 );
// //     EXPECT_DOUBLE_EQ( cvec1.get<double>( "par1" ), 4.2 );
// // }

// // TEST_F( _TEST_TITLE_, MappingCloneWorksCorrectly ) {
// //     cvec1.add_parameter( "par1", DoubleParameter( 1.0 ) );
// //     Mapping<double> *mapping = new ConfigurationMapping<double, double>(
// //         "par1", []( double d ) { return d * 2.0; }, cvec1 );
// //     mapping_ptr_t<double> ptr( mapping->clone() );
// //     mapping->apply( 4.2 );
// //     EXPECT_DOUBLE_EQ( cvec1.get<double>( "par1" ), 8.4 );
// // }

// TEST_F( _TEST_TITLE_, TrueValidationValidateReturnsCorrect ) {
//     dparam->add_test( is_greater_than<double>( 2.0 ) );
//     EXPECT_EQ( ( dparam->validate().result ), test_result_t::PASSED );
// }

// TEST_F( _TEST_TITLE_, TrueValidationPassedReturnsTrue ) {
//     dparam->add_test( is_greater_than<double>( 2.0 ) );
//     EXPECT_TRUE( dparam->passed() );
// }

// TEST_F( _TEST_TITLE_, FalseValidationValidateReturnsCorrect ) {
//     dparam->add_test( is_greater_than<double>( 6.0 ) );
//     EXPECT_EQ( ( dparam->validate().result ), test_result_t::FAILED );
// }

// TEST_F( _TEST_TITLE_, FalseValidationPassedReturnsFalse ) {
//     dparam->add_test( is_greater_than<double>( 6.0 ) );
//     EXPECT_TRUE( dparam->failed() );
// }

// TEST_F( _TEST_TITLE_, MultipleTrueValidationsReturnCorrect ) {
//     DoubleParameter dparam2(
//         "dparam2", 4.5,
//         vector<TypedValidation<double>> { is_greater_than<double>( 2.0 ),
//                                           is_less_than<double>( 6.0 ) } );
//     EXPECT_TRUE( dparam2.passed() );
// }

// TEST_F( _TEST_TITLE_, FlagArgumentSetsProperly ) {
//     FlagArgument flag( "testflag", "Test flag for unit tests" );
//     EXPECT_FALSE( flag.was_set() );
//     flag.set_value( true );
//     EXPECT_TRUE( flag.was_set() );
// }

// TEST_F( _TEST_TITLE_, FlagArgumentThrowsIfSettingVector ) {
//     FlagArgument flag( "testflag", "Test flag for unit tests" );
//     EXPECT_THROW(
//         { flag.set_value( std::vector<bool> { true, true, true } ); },
//         TooManyValues );
// }

// TEST_F( _TEST_TITLE_, SingleArgumentSetsProperly ) {
//     SingleValueArgument<double> arg( "testarg", "Test flag for unit tests"
//     ); EXPECT_FALSE( arg.was_set() ); arg.set_value( 3.0 ); EXPECT_TRUE(
//     arg.was_set() ); EXPECT_DOUBLE_EQ( arg.as_double(), 3.0 );
//     std::vector<double> tv = arg.as_doubles();
//     EXPECT_EQ( tv.size(), 1 );
//     EXPECT_DOUBLE_EQ( tv[ 0 ], 3.0 );
// }

// TEST_F( _TEST_TITLE_, SingleArgumentThrowsIfSettingVector ) {
//     SingleValueArgument<int> arg( "testarg", "Test flag for unit tests" );
//     EXPECT_THROW(
//         { arg.set_value( std::vector<int> { 1, 2, 3 } ); }, TooManyValues );
// }

// TEST_F( _TEST_TITLE_, MultiArgumentSetsProperly ) {
//     MultiValueArgument<double> arg( "testarg", "Test flag for unit tests" );
//     EXPECT_FALSE( arg.was_set() );
//     arg.set_value( 3.0 );
//     EXPECT_TRUE( arg.was_set() );
//     EXPECT_DOUBLE_EQ( arg.as_double(), 3.0 );
//     std::vector<double> tv = arg.as_doubles();
//     EXPECT_EQ( tv.size(), 1 );
//     EXPECT_DOUBLE_EQ( tv[ 0 ], 3.0 );
// }

// TEST_F( _TEST_TITLE_, MultiArgumentDoesNotThrowIfSettingVector ) {
//     MultiValueArgument<int> arg( "testarg", "Test flag for unit tests" );
//     EXPECT_NO_THROW( { arg.set_value( std::vector<int> { 1, 2, 3 } ); } );
// }

// TEST_F( _TEST_TITLE_, ArgumentSetKeepsArguments ) {
//     ArgumentSet argset;
//     ASSERT_EQ( argset.count(), 0 );
//     argset.add_argument(
//         SingleValueArgument<int>( "testarg", "Test argument", -4 ) );
//     EXPECT_EQ( argset.count(), 1 );
//     EXPECT_EQ( argset.argument( "testarg" ).as_int(), -4 );
//     argset.add_argument(
//         SingleValueArgument<string>( "teststr", "Test string", "5" ) );
//     EXPECT_EQ( argset.count(), 2 );
//     EXPECT_EQ( argset.argument( "teststr" ).as_string(), "5" );
//     EXPECT_EQ( argset.argument( "teststr" ).as_int(), 5 );
// }

// TEST_F( _TEST_TITLE_, ParserParsesProperly ) {
//     vector<string> tokens { "--testarg", "-4", "--teststr", "5" };
//     ArgumentSet argset;
//     argset.add_argument(
//         SingleValueArgument<int>( "testarg", "Test argument" ) );
//     argset.add_argument(
//         SingleValueArgument<string>( "teststr", "Test string" ) );
//     CommandLineArgumentParser parser;
//     parser.load( tokens ).parse( argset );
//     EXPECT_EQ( argset.count(), 2 );
//     EXPECT_EQ( argset.argument( "testarg" ).as_int(), -4 );
//     EXPECT_EQ( argset.argument( "teststr" ).as_string(), "5" );
// }

// TEST_F( _TEST_TITLE_, TestHelpText ) {
//     HelpTextOrganizerSection base( "Help Text Tester" );
//     // base.add_subsection( HelpTextParagraphSection(
//     //     "Paragraph Section 1",
//     //     "This is a long string of text.  This is a long string of text.
//     This "
//     //     "is a long string of text.  This is a long string of text.  This
//     is a "
//     //     "long string of text.  This is a long string of text.  This is a
//     long "
//     //     "string of text.  This is a long string of text.  This is a long
//     "
//     //     "string of text.  This is a long string of text.<br>This is after
//     a "
//     //     "newline." ) );
//     // base.add_subsection( HelpTextParagraphSection(
//     //     "Paragraph Section 2",
//     //     "This is a long string of text.  This is a long string of text.
//     This "
//     //     "is a long string of text.  This is a long string of
//     text.<br>This is "
//     //     "after a newline.  This is a "
//     //     "long string of text.  This is a long string of text.  This is a
//     long "
//     //     "string of text.  This is a long string of text.  This is a long
//     "
//     //     "string of text.  This is a long string of text." ) );

//     ArgumentSet argset;
//     argset.add_required_argument<int>( "arg1", "This is an integer argument
//     that should receive one value." );
//     argset.add_multivalue_argument<double>( "arg2", "This is a
//     floating-point argument that can receive multiple values." );
//     argset.add_flag( "flag1", "This is a flag argument" );
//     base.add_subsection( HelpTextArgumentSection( "Arguments", argset ) );

//     HelpTextFormatter formatter;
//     formatter.format( base );
// }
