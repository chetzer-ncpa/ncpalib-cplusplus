#include "NCPA/configuration.hpp"
#include "NCPA/gtest.hpp"
#include "NCPA/strings.hpp"
#include "NCPA/units.hpp"

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <complex>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest-spi.h>

using namespace testing;
using namespace std;
using namespace NCPA::config;
using namespace NCPA::units;

#define _TEST_TITLE_ ConfigurationTest

enum class testenum { NO, YES, FIRST_ONLY };

template<>
struct NCPA::config::EnumMapping<testenum> {
    static constexpr std::pair<testenum, std::string_view> entries[] = {
        { testenum::NO, "NO" },
        { testenum::YES, "YES" },
        { testenum::FIRST_ONLY, "FIRST_ONLY" }
    };
};

namespace adl_enum_ns {
    enum class AdlMode { Fast, Slow };

    inline bool from_string( std::string_view s, AdlMode& out ) {
        if (s == "fast") {
            out = AdlMode::Fast;
            return true;
        }
        if (s == "slow") {
            out = AdlMode::Slow;
            return true;
        }
        return false;
    }

    inline std::string to_string( AdlMode m ) {
        return m == AdlMode::Fast ? "fast" : "slow";
    }
}  // namespace adl_enum_ns

class DemoSolver : public Configurable<DemoSolver> {
    public:
        DemoSolver() {
            add_parameter(
                Parameter( "iterations", 100 )
                    .set_description( "Maximum solver iterations." )
                    .add_validation( validators::is_positive<int>() ) );
            add_parameter(
                Parameter( "altitude", 2.0, KILOMETERS )
                    .set_description(
                        "Source altitude above ground level for propagation." )
                    .add_validation(
                        validators::greater_than(
                            WithUnits<double>( 0.0, METERS ) ) )
                    .add_validation(
                        validators::units_convertible_to( METERS ) ) );
            add_parameter(
                Parameter( "mode", testenum::YES )
                    .set_description( "Output control mode." )
                    .add_validation(
                        validators::is_valid_enum<testenum>() ) );
        }
};

class OtherConfigurable : public Configurable<OtherConfigurable> {};

class _TEST_TITLE_ : public ::testing::Test {
    protected:
        void SetUp() override {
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
        }

        double dval;
        vector<int> ivals;
        vector<double> dvals;
        vector<string> strvals;
        vector<testenum> enumvals;
        Parameter sparam, vparam, param, sparam_u, vparam_u, eparam, evparam;
        Configuration config;
};

///////////////////////////////////////////////////
// Parameter tests

TEST_F( _TEST_TITLE_, DefaultConstructorDefaultsToFalse ) {
    EXPECT_FALSE( param.value<bool>() );
}

TEST_F( _TEST_TITLE_, DefaultConstructorHasNoTag ) {
    EXPECT_TRUE( param.tag().empty() );
}

TEST_F( _TEST_TITLE_, NonConstCopyConstructorWorks ) {
    Parameter copy( sparam_u );
    EXPECT_EQ( copy.tag(), "sparam_u" );
    EXPECT_DOUBLE_EQ( copy.as<double>(), dval );
    ASSERT_TRUE( copy.has_units() );
    EXPECT_TRUE( copy.units()->equals( KILOMETERS ) );
}

TEST_F( _TEST_TITLE_, DoubleValueConverts ) {
    EXPECT_DOUBLE_EQ( sparam.as<double>(), dval );
    EXPECT_EQ( sparam.as<int>(), static_cast<int>( dval ) );
    EXPECT_EQ( sparam.as<string>(), "4.2" );
    EXPECT_EQ( sparam.as<size_t>(), 4u );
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

TEST_F( _TEST_TITLE_, StringBoolComplexAndVectorBoolStorageWork ) {
    Parameter pstr( "greeting", "hello" );
    EXPECT_EQ( pstr.as<std::string>(), "hello" );
    EXPECT_EQ( pstr.type_name(), "string" );

    Parameter pbool( "flag", "true" );
    EXPECT_TRUE( pbool.as<bool>() );
    pbool.set( "FALSE" );
    EXPECT_FALSE( pbool.as<bool>() );

    Parameter pbig( "big", "18446744073709551615" );
    EXPECT_EQ( pbig.as<uint64_t>(), 18446744073709551615ULL );

    Parameter pvbool( "flags", std::vector<bool> { true, false, true } );
    auto vb = pvbool.as<std::vector<bool>>();
    ASSERT_EQ( vb.size(), 3u );
    EXPECT_TRUE( vb[ 0 ] );
    EXPECT_FALSE( vb[ 1 ] );
    EXPECT_TRUE( vb[ 2 ] );
    EXPECT_EQ( pvbool.format_value(), "[true, false, true]" );

    Parameter pcpx( "z", std::complex<float>( 1.5f, -2.5f ), METERS );
    EXPECT_NEAR( pcpx.as<std::complex<double>>().real(), 1.5, 1e-6 );
    EXPECT_NEAR( pcpx.as<std::complex<double>>().imag(), -2.5, 1e-6 );
    EXPECT_TRUE( pcpx.units()->equals( METERS ) );
}

TEST_F( _TEST_TITLE_, ParameterFromStringParsesWithUnits ) {
    auto p1 = Parameter::from_string<double>( "dist", "120 km" );
    EXPECT_EQ( p1.tag(), "dist" );
    EXPECT_DOUBLE_EQ( p1.as<double>(), 120.0 );
    ASSERT_TRUE( p1.has_units() );
    EXPECT_TRUE( p1.units()->equals( KILOMETERS ) );

    auto p2 = Parameter::from_string<std::vector<double>>( "pts", "1km 500m" );
    ASSERT_EQ( p2.size(), 2u );
    EXPECT_DOUBLE_EQ( p2.as<std::vector<double>>()[ 0 ], 1.0 );
    EXPECT_DOUBLE_EQ( p2.as<std::vector<double>>()[ 1 ], 0.5 );
    EXPECT_TRUE( p2.units()->equals( KILOMETERS ) );

    auto p3 = Parameter::from_string<std::complex<double>>( "z", "3+4i m" );
    EXPECT_DOUBLE_EQ( p3.as<std::complex<double>>().real(), 3.0 );
    EXPECT_DOUBLE_EQ( p3.as<std::complex<double>>().imag(), 4.0 );
    EXPECT_TRUE( p3.units()->equals( METERS ) );
}

TEST_F( _TEST_TITLE_, EnumParameterWorksWithMappingAndAdlFallback ) {
    EXPECT_EQ( eparam.as<testenum>(), testenum::YES );

    auto pe = Parameter::from_string<testenum>( "mode", "first_only" );
    EXPECT_EQ( pe.as<testenum>(), testenum::FIRST_ONLY );
    EXPECT_EQ( enum_to_string( pe.as<testenum>() ), "FIRST_ONLY" );
    EXPECT_EQ( enum_names<testenum>().size(), 3u );

    Parameter pstr( "mode", "YES" );
    EXPECT_EQ( pstr.as<testenum>(), testenum::YES );

    EXPECT_THROW(
        { (void)Parameter::from_string<testenum>( "mode", "INVALID" ); },
        InvalidEnum );

    // ADL fallback
    auto padl = Parameter::from_string<adl_enum_ns::AdlMode>( "speed", "slow" );
    EXPECT_EQ( padl.as<adl_enum_ns::AdlMode>(), adl_enum_ns::AdlMode::Slow );
    EXPECT_EQ( enum_to_string( padl.as<adl_enum_ns::AdlMode>() ), "slow" );
}

TEST_F( _TEST_TITLE_, EnumVectorWorks ) {
    for (size_t i = 0; i < enumvals.size(); ++i) {
        EXPECT_EQ( evparam.as<vector<testenum>>().at( i ), enumvals.at( i ) );
    }
}

TEST_F( _TEST_TITLE_, TagsAndDescriptionsWork ) {
    EXPECT_EQ( vparam.tag(), "vparam" );
    EXPECT_EQ( sparam.tag(), "sparam" );
    EXPECT_EQ( eparam.tag(), "eparam" );
    EXPECT_EQ( evparam.tag(), "evparam" );
    EXPECT_EQ( vparam_u.tag(), "vparam_u" );

    sparam.set_description( "Scalar parameter" );
    EXPECT_EQ( sparam.description(), "Scalar parameter" );
}

TEST_F( _TEST_TITLE_, HasUnitsAndUnitsRejectionAreCorrect ) {
    EXPECT_TRUE( sparam.supports_units() );
    EXPECT_FALSE( sparam.has_units() );
    EXPECT_FALSE( eparam.supports_units() );
    EXPECT_FALSE( eparam.has_units() );
    EXPECT_THROW(
        { Parameter bad( "s", "hello", &KILOMETERS ); }, UnitsNotSupported );
}

TEST_F( _TEST_TITLE_, AsWithUnitsWorksCorrectly ) {
    ASSERT_TRUE( sparam_u.has_units() );
    auto wu = sparam_u.as_with_units<double>();
    EXPECT_DOUBLE_EQ( wu.get(), dval );
    EXPECT_TRUE( wu.get_units()->equals( KILOMETERS ) );
}

TEST_F( _TEST_TITLE_, ScalarUnitsConvertCorrectly ) {
    ASSERT_TRUE( sparam_u.has_units() );
    ASSERT_TRUE( sparam_u.units()->equals( KILOMETERS ) );
    sparam_u.convert_units( METERS );
    EXPECT_DOUBLE_EQ( sparam_u.as<double>(), dval * 1000.0 );
}

TEST_F( _TEST_TITLE_, VectorUnitsConvertCorrectly ) {
    ASSERT_TRUE( vparam_u.has_units() );
    ASSERT_TRUE( vparam_u.units()->equals( METERS ) );
    vparam_u.convert_units( KILOMETERS );
    for (size_t i = 0; i < dvals.size(); ++i) {
        EXPECT_DOUBLE_EQ( vparam_u.as<vector<double>>().at( i ),
                          dvals.at( i ) * 0.001 );
    }
}

///////////////////////////////////////////////////
// Validation tests

TEST_F( _TEST_TITLE_, ParameterValidationsAccumulateResults ) {
    Parameter p( "val", 4.5 );
    EXPECT_TRUE( p.passed() );
    EXPECT_FALSE( p.failed() );

    p.add_validation( validators::is_positive<double>() )
        .add_validation( validators::in_range( 1.0, 10.0 ) );
    EXPECT_TRUE( p.is_valid() );

    p.set( -2.0 );
    ValidationResult res = p.validate();
    EXPECT_FALSE( res );
    EXPECT_EQ( res.messages.size(), 2u );
    EXPECT_FALSE( res.summary().empty() );
}

TEST_F( _TEST_TITLE_, UnitAwareValidatorsConvertBeforeComparing ) {
    Parameter alt( "alt", 1.5, KILOMETERS );
    alt.add_validation(
           validators::greater_than( WithUnits<double>( 500.0, METERS ) ) )
        .add_validation(
            validators::in_range( WithUnits<double>( 0.0, METERS ),
                                  WithUnits<double>( 5000.0, METERS ) ) )
        .add_validation( validators::units_convertible_to( "m" ) );
    EXPECT_TRUE( alt.is_valid() );

    alt.set( 200.0, METERS );
    EXPECT_TRUE( alt.failed() );

    alt.set( 1.5, KELVIN );
    EXPECT_TRUE( alt.failed() );
}

TEST_F( _TEST_TITLE_, EnumVectorAndFileValidatorsWork ) {
    Parameter pe( "mode", static_cast<int>( 99 ) );
    pe.add_validation( validators::is_valid_enum<testenum>() );
    EXPECT_TRUE( pe.failed() );
    pe.set( testenum::NO );
    EXPECT_TRUE( pe.passed() );

    Parameter pv( "depths", std::vector<double> { 1.0, -2.0, 3.0 },
                  KILOMETERS );
    pv.add_validation( validators::non_empty() )
        .add_validation( validators::min_size( 2 ) )
        .add_validation( validators::max_size( 5 ) )
        .add_validation( validators::all_elements<double>(
            validators::greater_than( WithUnits<double>( 0.0, METERS ) ) ) );
    EXPECT_TRUE( pv.failed() );
    pv.set( std::vector<double> { 1.0, 2.0, 3.0 }, KILOMETERS );
    EXPECT_TRUE( pv.passed() );

    std::filesystem::path tmp
        = std::filesystem::temp_directory_path() / "ncpa_cfg_val_test.txt";
    {
        std::ofstream f( tmp );
        f << "test\n";
    }
    Parameter pfile( "infile", tmp.string() );
    pfile.add_validation( validators::file_exists() );
    EXPECT_TRUE( pfile.passed() );
    std::filesystem::remove( tmp );
    EXPECT_TRUE( pfile.failed() );
}

///////////////////////////////////////////////////
// Configuration tests

TEST_F( _TEST_TITLE_, ConfigurationAcceptsAndCreatesParameters ) {
    config.set( "sparam", sparam );
    EXPECT_DOUBLE_EQ( config.get<double>( "sparam" ), dval );

    config.set( "sparam1", 3.444 );
    EXPECT_DOUBLE_EQ( config.get<double>( "sparam1" ), 3.444 );
}

TEST_F( _TEST_TITLE_, ConfigurationGetsNameFromParameter ) {
    config.set( sparam );
    EXPECT_DOUBLE_EQ( config.get<double>( "sparam" ), dval );
}

TEST_F( _TEST_TITLE_, ConfigurationThrowsOnAnonymousParameters ) {
    EXPECT_NO_THROW( config.set( sparam ) );
    sparam.set_tag( "" );
    EXPECT_THROW( { config.set( sparam ); }, UnnamedParameter );
}

TEST_F( _TEST_TITLE_, ConfigurationSetPreservesMetadataAndValidations ) {
    Parameter alt( "alt", 2.0, KILOMETERS );
    alt.set_description( "Altitude" )
        .add_validation( validators::is_positive<double>() );
    config.set( alt );

    config.set( "alt", 3.5 );
    EXPECT_EQ( config.parameter( "alt" ).description(), "Altitude" );
    EXPECT_TRUE( config.parameter( "alt" ).units()->equals( KILOMETERS ) );
    EXPECT_DOUBLE_EQ( config.get_as<double>( "alt", METERS ), 3500.0 );
    EXPECT_TRUE( config.is_valid() );

    config.set( "alt", -1.0 );
    EXPECT_TRUE( config.failed() );
}

TEST_F( _TEST_TITLE_, ConfigurationParameterThrowsOnMissingKey ) {
    EXPECT_THROW( { (void)config.parameter( "missing" ); }, std::out_of_range );
    EXPECT_FALSE( config.contains( "missing" ) );

    config[ "auto_tagged" ].set( 7 );
    EXPECT_EQ( config.parameter( "auto_tagged" ).tag(), "auto_tagged" );
}

///////////////////////////////////////////////////
// Configurable tests

TEST_F( _TEST_TITLE_, ConfigurableFluentApiAndValidationWork ) {
    DemoSolver solver;
    EXPECT_TRUE( solver.is_valid() );
    EXPECT_EQ( solver.get_parameter<int>( "iterations" ), 100 );
    EXPECT_DOUBLE_EQ( solver.get_parameter_as<double>( "altitude", METERS ),
                      2000.0 );
    EXPECT_EQ( solver.get_parameter<testenum>( "mode" ), testenum::YES );

    solver.set_parameter( "iterations", 250 )
        .set_parameter( "altitude", 500.0, METERS )
        .set_parameter( "mode", "FIRST_ONLY" );
    EXPECT_TRUE( solver.is_valid() );
    EXPECT_EQ( solver.get_parameter<int>( "iterations" ), 250 );
    EXPECT_DOUBLE_EQ( solver.get_parameter_as<double>( "altitude", KILOMETERS ),
                      0.5 );
    EXPECT_EQ( solver.get_parameter<testenum>( "mode" ), testenum::FIRST_ONLY );

    solver.set_parameter( "iterations", -5 );
    EXPECT_TRUE( solver.failed() );
    std::string report = solver.validation_report();
    EXPECT_NE( report.find( "iterations" ), std::string::npos );
}

TEST_F( _TEST_TITLE_, ConfigurableCopiesParametersAcrossTypes ) {
    DemoSolver solver;
    OtherConfigurable other;
    other.copy_parameters_from( solver );
    EXPECT_TRUE( other.has_parameter( "altitude" ) );
    EXPECT_EQ( other.get_parameter<testenum>( "mode" ), testenum::YES );
    EXPECT_TRUE( other.is_valid() );
}

TEST_F( _TEST_TITLE_, ConfigurableGeneratesHelpText ) {
    DemoSolver solver;
    HelpOptions opts;
    opts.title    = "DemoSolver Options";
    opts.preamble = "Configure the iterative solver parameters.";

    std::string help = solver.help_text( opts );
    EXPECT_NE( help.find( "DemoSolver Options" ), std::string::npos );
    EXPECT_NE( help.find( "--altitude <double> [units: km]" ),
               std::string::npos );
    EXPECT_NE( help.find( "Source altitude above ground level" ),
               std::string::npos );
    EXPECT_NE( help.find( "Default: 2 km" ), std::string::npos );
    EXPECT_NE( help.find( "Constraints:" ), std::string::npos );
    EXPECT_NE( help.find( "one of {NO, YES, FIRST_ONLY}" ), std::string::npos );
}

///////////////////////////////////////////////////
// Argument, ArgumentSet & CommandLineParser tests

TEST_F( _TEST_TITLE_, ArgumentSetFromConfigurableAndPreprocessingActionWork ) {
    DemoSolver solver;
    ArgumentSet args = solver.make_argument_set();
    args.add_argument(
        Argument::from_parameter<testenum>( solver.parameter( "mode" ) ) );
    args.add_alias( "altitude", "a" ).add_alias( "iterations", "n" );

    args.add_argument(
        Argument::single<std::string>( "preset",
                                       "Preset profile (fast|accurate)" )
            .on_apply( []( const Argument& a, Configuration& cfg ) {
                if (a.as<std::string>() == "fast") {
                    cfg.set( "iterations", 25 );
                    cfg.set( "mode", testenum::NO );
                } else if (a.as<std::string>() == "accurate") {
                    cfg.set( "iterations", 1000 );
                    cfg.set( "mode", testenum::FIRST_ONLY );
                } else {
                    throw std::invalid_argument( "Unknown preset" );
                }
            } ) );

    // Preset sets iterations=25, then -n 400 overrides it in CLI order
    CommandLineParser cli( { "--preset", "fast", "-n", "400", "-a", "120", "km",
                             "--mode=first_only", "--", "--literal-pos" } );
    auto res = cli.parse_and_apply( args, solver );
    ASSERT_TRUE( res.ok() );
    EXPECT_EQ( solver.get_parameter<int>( "iterations" ), 400 );
    EXPECT_DOUBLE_EQ( solver.get_parameter_as<double>( "altitude", METERS ),
                      120000.0 );
    EXPECT_EQ( solver.get_parameter<testenum>( "mode" ), testenum::FIRST_ONLY );
    ASSERT_EQ( res.positional_args.size(), 1u );
    EXPECT_EQ( res.positional_args[ 0 ], "--literal-pos" );
}

TEST_F( _TEST_TITLE_, CommandLineParserHandlesFlagsNegativeNumbersAndUnits ) {
    ArgumentSet args;
    args.add_flag( "verbose", "Enable verbose logging" ).add_alias( "v" );
    args.add_optional<int>( "offset", "Signed offset", 0 );
    args.add_multivalue<double>( "depths", "Receiver depths" );

    CommandLineParser cli(
        { "-v", "--offset", "-42", "--depths", "1km", "500m" } );
    auto res = cli.parse( args );
    ASSERT_TRUE( res.ok() );
    EXPECT_TRUE( args.argument( "verbose" ).as<bool>() );
    EXPECT_EQ( args.argument( "offset" ).as<int>(), -42 );
    auto depths = args.argument( "depths" ).as<std::vector<double>>();
    ASSERT_EQ( depths.size(), 2u );
    EXPECT_DOUBLE_EQ( depths[ 0 ], 1.0 );
    EXPECT_DOUBLE_EQ( depths[ 1 ], 0.5 );
    EXPECT_TRUE( args.argument( "depths" ).parameter().units()->equals(
        KILOMETERS ) );

    // Explicit flag =false
    CommandLineParser cli2( { "--verbose=false" } );
    auto res2 = cli2.parse( args );
    ASSERT_TRUE( res2.ok() );
    EXPECT_FALSE( args.argument( "verbose" ).as<bool>() );
}

TEST_F( _TEST_TITLE_, CommandLineParserReportsErrorsAndHelp ) {
    DemoSolver solver;
    ArgumentSet args = solver.make_argument_set();

    // Help anywhere in tokens
    auto rhelp = CommandLineParser( { "--iterations", "10", "--help" } )
                     .parse( args );
    EXPECT_TRUE( rhelp.help_requested() );

    // Unknown argument
    auto runk = CommandLineParser( { "--unknown-opt", "1" } ).parse( args );
    EXPECT_EQ( runk.status, parse_result_t::UNKNOWN_ARGUMENT );

    // Missing required argument
    ArgumentSet req;
    req.add_required<std::string>( "input", "Input file" );
    auto rreq = CommandLineParser( std::vector<std::string> {} ).parse( req );
    EXPECT_EQ( rreq.status, parse_result_t::REQUIRED_ARGUMENT_MISSING );

    // Validation failure after apply
    auto rval = CommandLineParser( { "--iterations", "-5" } )
                    .parse_and_apply( args, solver );
    EXPECT_EQ( rval.status, parse_result_t::VALIDATION_FAILED );
}

///////////////////////////////////////////////////
// Structured HelpSection & HelpFormatter tests

TEST_F( _TEST_TITLE_, StructuredHelpDocumentFormatsSectionsBoxesAndRequired ) {
    DemoSolver solver;
    ArgumentSet args = solver.make_argument_set();
    args.add_alias( "altitude", "a" );
    args.add_required<std::string>( "input", "Input atmosphere profile file." )
        .add_alias( "i" )
        .set_metavar( "FILE" );

    HelpSection doc( "NCPA Propagation Tool" );
    doc.add_paragraph( "Runs atmospheric acoustic propagation simulations." );

    HelpSection io_sec( "I/O Options" );
    io_sec.add_arguments( args, { "input" } );

    HelpSection solver_sec( "Solver Options" );
    solver_sec.add_arguments( args, { "altitude", "iterations", "mode" } );

    doc.add_subsection( io_sec ).add_subsection( solver_sec );

    HelpOptions opts;
    opts.box_style         = help_box_t::HEADER;
    opts.title_align       = help_align_t::CENTER;
    opts.separate_required = true;
    opts.line_width        = 72;

    std::string formatted = HelpFormatter( opts ).format( doc );
    EXPECT_NE( formatted.find( "+---" ), std::string::npos );
    EXPECT_NE( formatted.find( "NCPA Propagation Tool" ), std::string::npos );
    EXPECT_NE( formatted.find( "I/O Options" ), std::string::npos );
    EXPECT_NE( formatted.find( "Required:" ), std::string::npos );
    EXPECT_NE( formatted.find( "-i, --input <FILE> [required]" ),
               std::string::npos );
    EXPECT_NE( formatted.find( "Solver Options" ), std::string::npos );
    EXPECT_NE( formatted.find( "-a, --altitude <double> [units: km]" ),
               std::string::npos );
    EXPECT_NE( formatted.find( "Constraints:" ), std::string::npos );
}

TEST_F( _TEST_TITLE_, TagUnitSuffixParsesUnitsEquivalently ) {
    ArgumentSet args;
    args.add_optional<double>( "sourceheight", "Source height" );
    args.add_optional<double>( "z_source", "Z source" );
    args.add_optional<double>( "z_min", "Minimum Z" );
    args.add_multivalue<double>( "depths", "Depth list" );
    args.add_flag( "lossless", "Lossless flag" );
    args.add_optional<std::string>( "name", "Name" );

    // "--sourceheight_km 10" == "--sourceheight 10km"
    ArgumentSet a1 = args;
    auto r1 = CommandLineParser( { "--sourceheight_km", "10" } ).parse( a1 );
    EXPECT_TRUE( r1.ok() );
    EXPECT_DOUBLE_EQ( a1.argument( "sourceheight" ).as<double>(), 10.0 );
    EXPECT_EQ( a1.argument( "sourceheight" ).parameter().units(),
               &KILOMETERS );

    ArgumentSet a2 = args;
    auto r2 = CommandLineParser( { "--sourceheight", "10km" } ).parse( a2 );
    EXPECT_TRUE( r2.ok() );
    EXPECT_DOUBLE_EQ( a1.argument( "sourceheight" ).as<double>(),
                      a2.argument( "sourceheight" ).as<double>() );
    EXPECT_EQ( a1.argument( "sourceheight" ).parameter().units(),
               a2.argument( "sourceheight" ).parameter().units() );

    // Works with inline '=' and tags already containing '_'
    ArgumentSet a3 = args;
    auto r3 = CommandLineParser( { "--z_source_m=2500" } ).parse( a3 );
    EXPECT_TRUE( r3.ok() );
    EXPECT_DOUBLE_EQ( a3.argument( "z_source" ).as<double>(), 2500.0 );
    EXPECT_EQ( a3.argument( "z_source" ).parameter().units(), &METERS );

    // Works with multivalue arguments
    ArgumentSet a4 = args;
    auto r4
        = CommandLineParser( { "--depths_km", "1", "2.5", "5" } ).parse( a4 );
    EXPECT_TRUE( r4.ok() );
    auto d = a4.argument( "depths" ).as<std::vector<double>>();
    ASSERT_EQ( d.size(), 3u );
    EXPECT_DOUBLE_EQ( d[ 0 ], 1.0 );
    EXPECT_DOUBLE_EQ( d[ 1 ], 2.5 );
    EXPECT_DOUBLE_EQ( d[ 2 ], 5.0 );
    EXPECT_EQ( a4.argument( "depths" ).parameter().units(), &KILOMETERS );

    // Exact argument match (e.g. z_min where "min" is a unit) wins over suffix
    ArgumentSet a5 = args;
    auto r5        = CommandLineParser( { "--z_min", "5" } ).parse( a5 );
    EXPECT_TRUE( r5.ok() );
    EXPECT_DOUBLE_EQ( a5.argument( "z_min" ).as<double>(), 5.0 );
    EXPECT_EQ( a5.argument( "z_min" ).parameter().units(), nullptr );

    // Non-unit parameters do not accept unit suffixes
    ArgumentSet a6 = args;
    auto r6        = CommandLineParser( { "--lossless_m" } ).parse( a6 );
    EXPECT_EQ( r6.status, parse_result_t::UNKNOWN_ARGUMENT );
    auto r7 = CommandLineParser( { "--name_m", "abc" } ).parse( a6 );
    EXPECT_EQ( r7.status, parse_result_t::UNKNOWN_ARGUMENT );

    // Invalid unit suffix or conflicting characters fail cleanly
    auto r8 = CommandLineParser( { "--sourceheight_notunit", "10" } ).parse( a6 );
    EXPECT_EQ( r8.status, parse_result_t::UNKNOWN_ARGUMENT );
    auto r9 = CommandLineParser( { "--sourceheight_km", "10m" } ).parse( a6 );
    EXPECT_EQ( r9.status, parse_result_t::PARSE_ERROR );

    // Default units on Parameter are preserved when CLI omits units, and
    // overridden when CLI provides units (inline or via tag suffix)
    ArgumentSet a7;
    a7.add_optional<double>( "r_max", "Max range", 500.0 )
        .parameter()
        .set_units( KILOMETERS );
    auto r10 = CommandLineParser( { "--r_max", "250" } ).parse( a7 );
    EXPECT_TRUE( r10.ok() );
    EXPECT_DOUBLE_EQ( a7.argument( "r_max" ).as<double>(), 250.0 );
    EXPECT_EQ( a7.argument( "r_max" ).parameter().units(), &KILOMETERS );

    auto r11 = CommandLineParser( { "--r_max_m", "250000" } ).parse( a7 );
    EXPECT_TRUE( r11.ok() );
    EXPECT_DOUBLE_EQ( a7.argument( "r_max" ).as<double>(), 250000.0 );
    EXPECT_EQ( a7.argument( "r_max" ).parameter().units(), &METERS );
}

TEST_F( _TEST_TITLE_, TwoColumnHelpScalesAndCapsFlagColumn ) {
    auto split_lines = []( const std::string& s ) {
        std::vector<std::string> out;
        std::istringstream iss( s );
        std::string line;
        while (std::getline( iss, line )) {
            out.push_back( line );
        }
        return out;
    };

    // Case 1: Longest entry is below 40% of line_width -> column scales to it.
    ArgumentSet short_args;
    short_args.add_flag( "a", "First flag" );
    short_args.add_optional<int>( "count", "Total count", 5 );
    // "--count <int>" has length 13 (< 40% of 80 = 32).
    // With indent=2, column_gap=2 -> desc starts at column 2 + 13 + 2 = 17.
    HelpOptions opts;
    opts.line_width = 80;
    opts.indent     = 2;
    opts.column_gap = 2;

    std::string out1 = HelpFormatter( opts ).format( short_args );
    auto lines1      = split_lines( out1 );
    ASSERT_EQ( lines1.size(), 4u );
    EXPECT_EQ( lines1[ 0 ].find( "First flag" ), 17u );
    EXPECT_EQ( lines1[ 1 ].find( "Default: false" ), 17u );
    EXPECT_EQ( lines1[ 2 ].find( "Total count" ), 17u );
    EXPECT_EQ( lines1[ 3 ].find( "Default: 5" ), 17u );

    // Optional blank line between entries when enabled
    HelpOptions spaced_opts                = opts;
    spaced_opts.blank_line_between_entries = true;
    auto spaced_lines = split_lines( HelpFormatter( spaced_opts ).format( short_args ) );
    ASSERT_EQ( spaced_lines.size(), 5u );
    EXPECT_TRUE( spaced_lines[ 2 ].empty() );
    EXPECT_EQ( spaced_lines[ 3 ].find( "Total count" ), 17u );

    // Case 2: Longest entry exceeds 40% of line_width -> capped at 40%.
    ArgumentSet long_args;
    long_args.add_flag( "fast", "Fast mode" );
    long_args.add_optional<double>(
        "very_long_atmospheric_parameter_name",
        "Description that wraps onto the description column." );
    // line_width = 80 -> 40% cap = 32.
    // indent=2, flag_col=32, column_gap=2 -> desc starts at column 36.
    std::string out2 = HelpFormatter( opts ).format( long_args );
    auto lines2      = split_lines( out2 );

    bool found_fast = false;
    bool found_long_spec = false;
    bool found_long_desc = false;
    for (size_t i = 0; i < lines2.size(); ++i) {
        if (lines2[ i ].find( "--fast" ) != std::string::npos) {
            found_fast = true;
            EXPECT_EQ( lines2[ i ].find( "Fast mode" ), 36u );
        }
        if (lines2[ i ].find( "--very_long_atmospheric_parameter_name" )
            != std::string::npos) {
            found_long_spec = true;
            // Long spec is on its own line; description begins on the next line
            // aligned to column 36.
            EXPECT_EQ( lines2[ i ].find( "Description" ), std::string::npos );
            ASSERT_LT( i + 1, lines2.size() );
            EXPECT_EQ( lines2[ i + 1 ].find( "Description" ), 36u );
            found_long_desc = true;
        }
    }
    EXPECT_TRUE( found_fast );
    EXPECT_TRUE( found_long_spec );
    EXPECT_TRUE( found_long_desc );
}

///////////////////////////////////////////////////
// Argument groups and operation modes tests

TEST_F( _TEST_TITLE_, ArgumentGroupsOrganizeHelpTextAndAlignColumns ) {
    auto split_lines = []( const std::string& s ) {
        std::vector<std::string> out;
        std::istringstream iss( s );
        std::string line;
        while (std::getline( iss, line )) {
            out.push_back( line );
        }
        return out;
    };

    ArgumentSet args;
    args.add_flag( "verbose", "Enable verbose output" );

    // Style 1: build directly through group() handle
    auto range_grp = args.group( "Range Parameters" );
    range_grp.add_optional<double>( "maxrange", "Maximum range for calculation" )
        .parameter()
        .set_units( KILOMETERS );
    range_grp.add_optional<double>( "range_step", "Range step" )
        .parameter()
        .set_units( KILOMETERS );

    // Style 2: group already-defined arguments via add_group()
    args.add_optional<std::string>( "outfile", "Output file path" );
    args.add_group( "Output Parameters", "Controls where results are written.",
                    { "outfile" } );

    // Duplicate add is idempotent; nonexistent tag throws
    args.add_to_group( "Range Parameters", "maxrange" );
    EXPECT_EQ( args.find_group( "Range Parameters" ).arguments.size(), 2u );
    EXPECT_THROW( { args.add_to_group( "Range Parameters", "nope" ); },
                  ArgumentNotDefined );

    EXPECT_TRUE( args.has_groups() );
    EXPECT_TRUE( args.has_group( "Range Parameters" ) );
    EXPECT_TRUE( args.is_in_any_group( "maxrange" ) );
    EXPECT_FALSE( args.is_in_any_group( "verbose" ) );
    ASSERT_EQ( args.ungrouped_keys().size(), 1u );
    EXPECT_EQ( args.ungrouped_keys()[ 0 ], "verbose" );

    HelpOptions opts;
    opts.line_width   = 90;
    opts.indent       = 2;
    opts.column_gap   = 2;
    opts.show_default = false;

    std::string help = HelpFormatter( opts ).format( args );
    auto lines       = split_lines( help );

    // Verify order: ungrouped --verbose, blank line, Range Parameters,
    // --maxrange, --range_step, blank line, Output Parameters, description,
    // --outfile
    ASSERT_EQ( lines.size(), 9u );
    EXPECT_NE( lines[ 0 ].find( "  --verbose" ), std::string::npos );
    EXPECT_TRUE( lines[ 1 ].empty() );
    EXPECT_EQ( lines[ 2 ], "Range Parameters" );
    EXPECT_NE( lines[ 3 ].find( "  --maxrange <double> [units: km]" ),
               std::string::npos );
    EXPECT_NE( lines[ 4 ].find( "  --range_step <double> [units: km]" ),
               std::string::npos );
    EXPECT_TRUE( lines[ 5 ].empty() );
    EXPECT_EQ( lines[ 6 ], "Output Parameters" );
    EXPECT_EQ( lines[ 7 ], "Controls where results are written." );
    EXPECT_NE( lines[ 8 ].find( "  --outfile <string>" ), std::string::npos );

    // Unified description column across ungrouped and all groups
    size_t desc_col = lines[ 3 ].find( "Maximum range for calculation" );
    ASSERT_NE( desc_col, std::string::npos );
    EXPECT_EQ( lines[ 0 ].find( "Enable verbose output" ), desc_col );
    EXPECT_EQ( lines[ 4 ].find( "Range step" ), desc_col );
    EXPECT_EQ( lines[ 8 ].find( "Output file path" ), desc_col );

    // Optional group title underline
    HelpOptions ul_opts            = opts;
    ul_opts.underline_group_titles = true;
    std::string ul_help            = HelpFormatter( ul_opts ).format( args );
    EXPECT_NE( ul_help.find( "Range Parameters\n----------------\n" ),
               std::string::npos );

    // HelpSection::add_group pulls a single group cleanly
    HelpSection sec( "Subset" );
    sec.add_group( args, "Range Parameters" );
    std::string sec_help = HelpFormatter( opts ).format( sec );
    EXPECT_NE( sec_help.find( "Range Parameters" ), std::string::npos );
    EXPECT_NE( sec_help.find( "--maxrange" ), std::string::npos );
    EXPECT_EQ( sec_help.find( "--outfile" ), std::string::npos );
}

TEST_F( _TEST_TITLE_, OperationModeParsingAndValidationWork ) {
    ArgumentSet base;
    base.add_optional<double>( "maxrange", "Maximum range", 100.0 );

    auto bb = base.mode( "broadband", "Activate broadband mode" );
    bb.add_required<double>( "f_min", "Minimum frequency" );
    bb.add_required<double>( "f_max", "Maximum frequency" );
    bb.add_optional<double>( "f_step", "Frequency step", 0.1 );
    bb.add_optional<double>( "r_step", "Broadband range step" )
        .parameter()
        .set_units( KILOMETERS );

    // Non-flag cannot be a mode trigger; self-cycle rejected
    EXPECT_THROW( { base.add_mode( "maxrange", { "f_step" } ); },
                  std::invalid_argument );
    EXPECT_THROW( { base.add_to_mode( "broadband", "broadband" ); },
                  std::invalid_argument );

    // 1. Empty CLI: --broadband inactive, so f_min/f_max are NOT required
    {
        ArgumentSet a = base;
        auto res      = CommandLineParser( std::vector<std::string> {} ).parse( a );
        EXPECT_EQ( res.status, parse_result_t::NO_ARGUMENTS );
        EXPECT_TRUE( a.validate().passed );
    }

    // 2. Non-mode argument only: succeeds without --broadband
    {
        ArgumentSet a = base;
        auto res      = CommandLineParser( { "--maxrange", "250" } ).parse( a );
        EXPECT_TRUE( res.ok() );
        EXPECT_DOUBLE_EQ( a.argument( "maxrange" ).as<double>(), 250.0 );
        EXPECT_FALSE( a.is_mode_active( "broadband" ) );
    }

    // 3. Mode sub-argument WITHOUT --broadband -> INVALID_MODE_ARGUMENT
    {
        ArgumentSet a = base;
        auto res = CommandLineParser( { "--f_min", "0.1" } ).parse( a );
        EXPECT_EQ( res.status, parse_result_t::INVALID_MODE_ARGUMENT );
        EXPECT_FALSE( res.ok() );
        EXPECT_NE( res.summary().find( "--f_min" ), std::string::npos );
        EXPECT_NE( res.summary().find( "--broadband" ), std::string::npos );
        EXPECT_FALSE( a.validate().passed );
    }

    // 4. Tag-unit suffix on mode sub-argument without --broadband -> rejected
    {
        ArgumentSet a = base;
        auto res      = CommandLineParser( { "--r_step_m", "500" } ).parse( a );
        EXPECT_EQ( res.status, parse_result_t::INVALID_MODE_ARGUMENT );
        EXPECT_NE( res.summary().find( "--r_step" ), std::string::npos );
        EXPECT_NE( res.summary().find( "--broadband" ), std::string::npos );
    }

    // 5. Explicit --broadband=false with --f_min -> rejected
    {
        ArgumentSet a = base;
        auto res      = CommandLineParser(
                       { "--broadband=false", "--f_min", "0.1" } )
                       .parse( a );
        EXPECT_EQ( res.status, parse_result_t::INVALID_MODE_ARGUMENT );
    }

    // 6. --broadband active, missing required sub-arguments ->
    // REQUIRED_ARGUMENT_MISSING
    {
        ArgumentSet a = base;
        auto res      = CommandLineParser( { "--broadband", "--f_min", "0.1" } )
                       .parse( a );
        EXPECT_EQ( res.status, parse_result_t::REQUIRED_ARGUMENT_MISSING );
        EXPECT_NE( res.summary().find( "--f_max" ), std::string::npos );
        EXPECT_NE( res.summary().find( "--broadband" ), std::string::npos );
        EXPECT_FALSE( a.validate().passed );
    }

    // 7. --broadband with all required sub-arguments (even in reverse order)
    {
        ArgumentSet a = base;
        auto res
            = CommandLineParser( { "--f_min", "0.1", "--f_max", "2.5",
                                   "--r_step_m", "500", "--broadband" } )
                  .parse( a );
        ASSERT_TRUE( res.ok() );
        EXPECT_TRUE( a.is_mode_active( "broadband" ) );
        EXPECT_DOUBLE_EQ( a.argument( "f_min" ).as<double>(), 0.1 );
        EXPECT_DOUBLE_EQ( a.argument( "f_max" ).as<double>(), 2.5 );
        EXPECT_DOUBLE_EQ( a.argument( "r_step" ).as<double>(), 500.0 );
        EXPECT_EQ( a.argument( "r_step" ).parameter().units(), &METERS );
        EXPECT_TRUE( a.validate().passed );
    }

    // 8. parse_and_apply does NOT mutate Configuration on INVALID_MODE_ARGUMENT
    {
        Configuration cfg;
        cfg.set( "maxrange", 100.0 );
        cfg.set( "f_min", 1.0 );
        ArgumentSet a = base;
        a.argument( "maxrange" ).bind_to_parameter( "maxrange" );
        a.argument( "f_min" ).bind_to_parameter( "f_min" );
        auto res = CommandLineParser( { "--maxrange", "999", "--f_min", "5" } )
                       .parse_and_apply( a, cfg );
        EXPECT_EQ( res.status, parse_result_t::INVALID_MODE_ARGUMENT );
        EXPECT_DOUBLE_EQ( cfg.get<double>( "maxrange" ), 100.0 );
        EXPECT_DOUBLE_EQ( cfg.get<double>( "f_min" ), 1.0 );
    }

    // 9. Mode flag defaulting to true requires its required sub-arguments on
    // empty CLI unless disabled with --flag=false
    {
        ArgumentSet def_on;
        def_on.add_flag( "broadband", "Activate broadband mode", true );
        def_on.mode( "broadband" )
            .add_required<double>( "f_min", "Minimum frequency" );

        ArgumentSet a1 = def_on;
        auto r1 = CommandLineParser( std::vector<std::string> {} ).parse( a1 );
        EXPECT_EQ( r1.status, parse_result_t::REQUIRED_ARGUMENT_MISSING );

        ArgumentSet a2 = def_on;
        auto r2 = CommandLineParser( { "--broadband=false" } ).parse( a2 );
        EXPECT_TRUE( r2.ok() );

        ArgumentSet a3 = def_on;
        auto r3        = CommandLineParser( { "--f_min", "1.0" } ).parse( a3 );
        EXPECT_TRUE( r3.ok() );
    }
}

TEST_F( _TEST_TITLE_, SharedArgumentAcrossMultipleModesAndHelpFormatting ) {
    ArgumentSet base;
    base.add_flag( "verbose", "Verbose logging" );

    auto bb = base.mode( "broadband", "Activate broadband mode" );
    bb.add_required<double>( "f_min", "Minimum frequency" );
    bb.add_required<double>( "f_max", "Maximum frequency" );
    bb.add_optional<double>( "f_step", "Frequency step" );

    auto disp = base.mode( "dispersion", "Activate dispersion mode" );
    disp.add( "f_min", false )  // optional in dispersion mode
        .add( "f_max", true )   // required in dispersion mode
        .add_optional<int>( "n_modes", "Maximum number of modes" );

    // Shared args belong to both modes and are excluded from ungrouped keys
    EXPECT_EQ( base.parent_modes( "f_min" ).size(), 2u );
    EXPECT_TRUE( base.is_required_in_mode( "broadband", "f_min" ) );
    EXPECT_FALSE( base.is_required_in_mode( "dispersion", "f_min" ) );
    EXPECT_TRUE( base.is_required_in_mode( "dispersion", "f_max" ) );

    auto ungrouped = base.ungrouped_keys();
    ASSERT_EQ( ungrouped.size(), 3u );
    EXPECT_EQ( ungrouped[ 0 ], "verbose" );
    EXPECT_EQ( ungrouped[ 1 ], "broadband" );
    EXPECT_EQ( ungrouped[ 2 ], "dispersion" );

    // Neither mode active -> --f_min rejected naming both modes
    {
        ArgumentSet a = base;
        auto res      = CommandLineParser( { "--f_min", "0.5" } ).parse( a );
        EXPECT_EQ( res.status, parse_result_t::INVALID_MODE_ARGUMENT );
        EXPECT_NE( res.summary().find( "--broadband" ), std::string::npos );
        EXPECT_NE( res.summary().find( "--dispersion" ), std::string::npos );
    }

    // --dispersion active without --f_min (optional in dispersion), with --f_max
    {
        ArgumentSet a = base;
        auto res = CommandLineParser( { "--dispersion", "--f_max", "10.0" } )
                       .parse( a );
        EXPECT_TRUE( res.ok() );
        EXPECT_DOUBLE_EQ( a.argument( "f_max" ).as<double>(), 10.0 );
    }

    // --dispersion active with --f_min and --f_max -> ok
    {
        ArgumentSet a = base;
        auto res      = CommandLineParser(
                       { "--dispersion", "--f_min", "0.5", "--f_max", "10.0" } )
                       .parse( a );
        EXPECT_TRUE( res.ok() );
        EXPECT_DOUBLE_EQ( a.argument( "f_min" ).as<double>(), 0.5 );
    }

    // --dispersion active with --f_step (broadband-only) -> rejected
    {
        ArgumentSet a = base;
        auto res      = CommandLineParser( { "--dispersion", "--f_max", "10.0",
                                             "--f_step", "0.1" } )
                       .parse( a );
        EXPECT_EQ( res.status, parse_result_t::INVALID_MODE_ARGUMENT );
        EXPECT_NE( res.summary().find( "--f_step" ), std::string::npos );
        EXPECT_NE( res.summary().find( "--broadband" ), std::string::npos );
    }

    // Both modes active: --f_min is required because --broadband is active
    {
        ArgumentSet a = base;
        auto res      = CommandLineParser(
                       { "--broadband", "--dispersion", "--f_max", "10.0" } )
                       .parse( a );
        EXPECT_EQ( res.status, parse_result_t::REQUIRED_ARGUMENT_MISSING );
        EXPECT_NE( res.summary().find( "--f_min" ), std::string::npos );
    }

    // Help formatting: --f_min appears under BOTH modes (indented by
    // mode_indent), with [required] under --broadband and without [required]
    // under --dispersion, and NOT in the main top-level list
    HelpOptions opts;
    opts.line_width   = 90;
    opts.indent       = 2;
    opts.mode_indent  = 4;
    opts.column_gap   = 2;
    opts.show_default = false;

    std::string help = HelpFormatter( opts ).format( base );
    size_t pos_bb    = help.find( "  --broadband" );
    size_t pos_disp  = help.find( "  --dispersion" );
    ASSERT_NE( pos_bb, std::string::npos );
    ASSERT_NE( pos_disp, std::string::npos );
    EXPECT_LT( pos_bb, pos_disp );

    std::string bb_block   = help.substr( pos_bb, pos_disp - pos_bb );
    std::string disp_block = help.substr( pos_disp );

    EXPECT_NE( bb_block.find( "      --f_min <double> [required]" ),
               std::string::npos );
    EXPECT_NE( bb_block.find( "      --f_max <double> [required]" ),
               std::string::npos );
    EXPECT_NE( bb_block.find( "      --f_step <double>" ), std::string::npos );

    EXPECT_NE( disp_block.find( "      --f_min <double>  " ),
               std::string::npos );
    EXPECT_EQ( disp_block.find( "--f_min <double> [required]" ),
               std::string::npos );
    EXPECT_NE( disp_block.find( "      --f_max <double> [required]" ),
               std::string::npos );
    EXPECT_NE( disp_block.find( "      --n_modes <int>" ), std::string::npos );
    EXPECT_EQ( disp_block.find( "--f_step" ), std::string::npos );

    // Before --broadband, only --verbose appears (not --f_min)
    std::string before_bb = help.substr( 0, pos_bb );
    EXPECT_NE( before_bb.find( "  --verbose" ), std::string::npos );
    EXPECT_EQ( before_bb.find( "--f_min" ), std::string::npos );
}

TEST_F( _TEST_TITLE_, ModesInsideTitledGroupsAndNestedModesWork ) {
    ArgumentSet base;
    auto range_grp = base.group( "Range Parameters" );
    range_grp.add_optional<double>( "maxrange", "Maximum range" );

    auto mode_grp = base.group( "Operation Modes" );
    auto bb       = mode_grp.add_mode( "broadband", "Activate broadband mode" );
    bb.add_optional<double>( "f_min", "Minimum frequency" );
    auto win = bb.add_mode( "window", "Apply spectral window" );
    win.add_required<double>( "alpha", "Window alpha" );

    // Cycle check across nested modes
    EXPECT_THROW( { base.add_to_mode( "window", "broadband" ); },
                  std::invalid_argument );

    // Nested mode parsing
    {
        ArgumentSet a = base;
        auto res      = CommandLineParser( { "--broadband", "--window",
                                             "--alpha", "0.5" } )
                       .parse( a );
        EXPECT_TRUE( res.ok() );
        EXPECT_DOUBLE_EQ( a.argument( "alpha" ).as<double>(), 0.5 );
    }
    {
        ArgumentSet a = base;
        auto res      = CommandLineParser( { "--window", "--alpha", "0.5" } )
                       .parse( a );
        EXPECT_EQ( res.status, parse_result_t::INVALID_MODE_ARGUMENT );
    }
    {
        ArgumentSet a = base;
        auto res      = CommandLineParser( { "--broadband", "--window" } )
                       .parse( a );
        EXPECT_EQ( res.status, parse_result_t::REQUIRED_ARGUMENT_MISSING );
    }

    // Help text shows groups, mode indentation, and nested mode indentation in
    // both TWO_COLUMN and STACKED layouts
    HelpOptions opts;
    opts.line_width   = 90;
    opts.indent       = 2;
    opts.mode_indent  = 4;
    opts.show_default = false;

    std::string help = HelpFormatter( opts ).format( base );
    EXPECT_NE( help.find( "Range Parameters\n  --maxrange" ),
               std::string::npos );
    EXPECT_NE( help.find( "Operation Modes\n  --broadband" ),
               std::string::npos );
    EXPECT_NE( help.find( "\n      --f_min <double>" ), std::string::npos );
    EXPECT_NE( help.find( "\n      --window" ), std::string::npos );
    EXPECT_NE( help.find( "\n          --alpha <double> [required]" ),
               std::string::npos );

    HelpOptions stacked = opts;
    stacked.layout      = help_layout_t::STACKED;
    std::string shelp   = HelpFormatter( stacked ).format( base );
    EXPECT_NE( shelp.find( "\n      --f_min <double>\n" ), std::string::npos );
    EXPECT_NE( shelp.find( "\n          --alpha <double> [required]\n" ),
               std::string::npos );
}

TEST_F( _TEST_TITLE_, HelpSectionCommandWrappingIsShellCopyable ) {
    auto split_lines = []( const std::string& s ) {
        std::vector<std::string> out;
        std::istringstream iss( s );
        std::string line;
        while (std::getline( iss, line )) {
            out.push_back( line );
        }
        return out;
    };

    HelpSection doc( "Examples" );
    doc.add_command(
           "ncpaprop --atmosfile profile.dat --broadband --f_min 0.1 "
           "--f_max 1.0 --f_step 0.05 --maxrange 500 --title \"Summer "
           "Atmosphere Profile\" --tag 'single quoted'",
           "Run a broadband propagation calculation:" )
        .add_paragraph( "Single-frequency lossless run:" )
        .add_command( "ncpaprop --atmosfile profile.dat --freq 0.5 --lossless" );

    ASSERT_EQ( doc.commands().size(), 2u );
    ASSERT_EQ( doc.paragraphs().size(), 2u );
    ASSERT_EQ( doc.blocks().size(), 4u );

    HelpOptions opts;
    opts.line_width                  = 60;
    opts.command_indent              = 2;
    opts.command_continuation_indent = 4;

    std::string formatted = HelpFormatter( opts ).format( doc );
    auto lines            = split_lines( formatted );

    // Heading + underline + intro paragraph + wrapped command lines + blank
    // line + second intro paragraph + single-line command
    ASSERT_GE( lines.size(), 7u );
    EXPECT_EQ( lines[ 0 ], "Examples" );
    EXPECT_EQ( lines[ 1 ], "========" );
    EXPECT_EQ( lines[ 2 ], "Run a broadband propagation calculation:" );

    // Collect wrapped lines of the first command (up to the blank separator)
    std::vector<std::string> cmd1_lines;
    size_t idx = 3;
    while (idx < lines.size() && !lines[ idx ].empty()) {
        cmd1_lines.push_back( lines[ idx ] );
        ++idx;
    }
    ASSERT_GE( cmd1_lines.size(), 3u );

    // First line starts with 2 spaces; continuation lines start with 6 spaces;
    // every line fits within line_width; all non-final lines end with " \"
    // (never trailing space after '\'); final line does NOT end with '\'.
    EXPECT_EQ( cmd1_lines[ 0 ].substr( 0, 2 ), "  " );
    EXPECT_NE( cmd1_lines[ 0 ][ 2 ], ' ' );
    for (size_t i = 0; i < cmd1_lines.size(); ++i) {
        EXPECT_LE( cmd1_lines[ i ].size(), opts.line_width )
            << "Line exceeded line_width: " << cmd1_lines[ i ];
        if (i > 0) {
            EXPECT_EQ( cmd1_lines[ i ].substr( 0, 6 ), "      " );
            EXPECT_NE( cmd1_lines[ i ][ 6 ], ' ' );
        }
        if (i + 1 < cmd1_lines.size()) {
            ASSERT_GE( cmd1_lines[ i ].size(), 2u );
            EXPECT_EQ( cmd1_lines[ i ].substr( cmd1_lines[ i ].size() - 2 ),
                       " \\" );
        } else {
            EXPECT_NE( cmd1_lines[ i ].back(), '\\' );
        }
    }

    // Quoted strings must NOT be split across lines
    std::string cmd1_joined;
    for (const auto& ln : cmd1_lines) {
        cmd1_joined += ln + "\n";
    }
    EXPECT_NE( cmd1_joined.find( "\"Summer Atmosphere Profile\"" ),
               std::string::npos );
    EXPECT_NE( cmd1_joined.find( "'single quoted'" ), std::string::npos );

    // Re-tokenizing the wrapped output (which strips \<newline>) must yield
    // the exact same tokens as the original command
    auto orig_tokens
        = NCPA::config::details::tokenize_command( doc.commands()[ 0 ] );
    auto wrapped_tokens
        = NCPA::config::details::tokenize_command( cmd1_joined );
    EXPECT_EQ( wrapped_tokens, orig_tokens );

    // Blank line separates first example from second example
    ASSERT_LT( idx + 2, lines.size() );
    EXPECT_TRUE( lines[ idx ].empty() );
    EXPECT_EQ( lines[ idx + 1 ], "Single-frequency lossless run:" );
    // Short second command fits on one line with NO trailing backslash
    EXPECT_EQ(
        lines[ idx + 2 ],
        "  ncpaprop --atmosfile profile.dat --freq 0.5 --lossless" );

    // Standalone HelpFormatter::format_command and custom continuation string
    HelpOptions custom_opts          = opts;
    custom_opts.line_width           = 32;
    custom_opts.command_continuation = " ^";
    std::string win_cmd = HelpFormatter( custom_opts )
                              .format_command( "prog --alpha 1 --beta 2 --gamma 3" );
    EXPECT_NE( win_cmd.find( " ^\n      " ), std::string::npos );
    EXPECT_EQ( win_cmd.back(), '\n' );
    EXPECT_NE( win_cmd[ win_cmd.size() - 2 ], '^' );
}
