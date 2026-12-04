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
