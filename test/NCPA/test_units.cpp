#include "NCPA/arrays.hpp"
#include "NCPA/gtest.hpp"
#include "NCPA/math.hpp"
#include "NCPA/units.hpp"

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <cmath>
#include <complex>
#include <stdexcept>
#include <vector>

#include <gtest/gtest-spi.h>

using namespace std;
using namespace testing;
using namespace NCPA::units;

#define _TEST_TITLE_ NCPAUnitsLibraryTest

class _TEST_TITLE_ : public ::testing::Test {
    protected:
        void SetUp() override {
            M  = Unit( "m", { "meters" } );
            MM = Unit( "mm", { "millimeters" }, &M, 1.0e-3 );
            KM = Unit( "km", { "kilometers" }, &M, 1.0e3 );

            K    = Unit( "K", { "Kelvin" } );
            C    = Unit(
                "C", { "degrees C", "Celsius", "degC" }, &K,
                []( double c ) { return c + 273.15; },
                []( double k ) { return k - 273.15; } );
            F    = Unit(
                "F", { "degrees F", "Fahrenheit", "degF" }, &C,
                []( double f ) { return ( f - 32.0 ) * 5.0 / 9.0; },
                []( double c ) { return c * 9.0 / 5.0 + 32.0; } );
            FAKE = Unit(
                "FAKE", {}, &F,
                []( double v ) { return v - 5.0; },
                []( double v ) { return v + 5.0; } );

            testval1 = 4.35;

            Cvec = { 0.0, 100.0, 200.0 };
            Fvec = { 32.0, 212.0, 392.0 };

            freezing  = WithUnits<double>( 0.0, CELSIUS );
            boiling   = WithUnits<double>( 100.0, CELSIUS );
            halfway   = WithUnits<double>( 50.0, CELSIUS );
            s1        = WithUnits<double>( boiling );
            s2        = WithUnits<double>( freezing );
            firstLeg  = WithUnits<double>( 10.0, METERS );
            secondLeg = WithUnits<double>( 20.0, METERS );
            thirdLeg  = WithUnits<double>( 0.03, KILOMETERS );

            v2 = WithUnits<std::vector<double>>( kms, KILOMETERS );
            v3 = WithUnits<std::vector<double>>( kms, "kilometers" );
            WithUnits<double> s( 10.0, CELSIUS );
            v4 = WithUnits<std::vector<double>>( s );
            v5 = WithUnits<std::vector<double>>( { 10.0 }, CELSIUS );
            v6 = WithUnits<std::vector<double>>( v4 );
            v8 = WithUnits<std::vector<double>>( hottemps, CELSIUS );
            v9 = WithUnits<std::vector<double>>( hottemps, "F" );
            v0 = WithUnits<std::vector<double>>();
        }

        Unit M, MM, KM, K, C, F, FAKE;
        double testval1;
        std::vector<double> Cvec, Fvec;

        WithUnits<double> freezing, boiling, halfway, s0, s1, s2;
        WithUnits<double> firstLeg, secondLeg, thirdLeg;

        WithUnits<std::vector<double>> v1, v2, v3, v4, v5, v6, v8, v9, v0;
        std::vector<double> kms = { 1.0, 2.0, 3.0, 4.0, 5.0,
                                    4.0, 3.0, 2.0, 1.0, 0.0 };
        std::vector<double> temps    = { 10, 20, 30, 40, 50 };
        std::vector<double> hottemps = { 50, 60, 70, 80, 90, 100 };
};

TEST_F( _TEST_TITLE_, ReferenceReturnedCorrectly ) {
    EXPECT_TRUE( K.reference()->equals( K ) );
    EXPECT_TRUE( F.reference()->equals( C ) );
    EXPECT_FALSE( F.reference()->equals( K ) );
}

TEST_F( _TEST_TITLE_, IsConvertibleToReturnsTrueForCommonReference ) {
    EXPECT_TRUE( M.is_convertible_to( MM ) );
    EXPECT_TRUE( F.is_convertible_to( K ) );
}

TEST_F( _TEST_TITLE_, IsConvertibleToReturnsFalseForNoCommonReference ) {
    EXPECT_FALSE( M.is_convertible_to( C ) );
    EXPECT_FALSE( K.is_convertible_to( M ) );
}

TEST_F( _TEST_TITLE_, BaseReferencesSelfIdentify ) {
    EXPECT_TRUE( M.is_base_reference() );
    EXPECT_FALSE( MM.is_base_reference() );
}

TEST_F( _TEST_TITLE_, EqualsReturnsTrueForEquality ) {
    EXPECT_TRUE( C.equals( C ) );
    Unit Ccopy(
        "C", { "degrees C", "Celsius", "degC" }, &K,
        []( double c ) { return c + 273.15; },
        []( double k ) { return k - 273.15; } );
    EXPECT_TRUE( Ccopy.equals( C ) );
}

TEST_F( _TEST_TITLE_, EqualsReturnsFalseForInequality ) {
    EXPECT_FALSE( C.equals( F ) );
    EXPECT_FALSE( C.equals( nullptr ) );
    Unit Crenamed(
        "Cdup", { "degrees C", "Celsius", "degC" }, &K,
        []( double c ) { return c + 273.15; },
        []( double k ) { return k - 273.15; } );
    EXPECT_FALSE( Crenamed.equals( C ) );
    Unit CwrongRef(
        "C", {}, &M,
        []( double c ) { return c + 273.15; },
        []( double k ) { return k - 273.15; } );
    EXPECT_FALSE( CwrongRef.equals( C ) );
}

TEST_F( _TEST_TITLE_, ToReferenceWorksCorrectly ) {
    EXPECT_DOUBLE_EQ( M.to_reference( 3.0 ), 3.0 );
    EXPECT_DOUBLE_EQ( MM.to_reference( 10000.0 ), 10.0 );
    EXPECT_DOUBLE_EQ( C.to_reference( 0.0 ), 273.15 );
    EXPECT_DOUBLE_EQ( F.to_reference( 212.0 ), 100.0 );
    EXPECT_DOUBLE_EQ( FAKE.to_reference( 5.0 ), 0.0 );
}

TEST_F( _TEST_TITLE_, FromReferenceWorksCorrectly ) {
    EXPECT_DOUBLE_EQ( M.from_reference( 3.0 ), 3.0 );
    EXPECT_DOUBLE_EQ( MM.from_reference( 10000.0 ), 10000000.0 );
    EXPECT_DOUBLE_EQ( C.from_reference( 0.0 ), -273.15 );
    EXPECT_DOUBLE_EQ( F.from_reference( 0.0 ), 32.0 );
    EXPECT_DOUBLE_EQ( FAKE.from_reference( 5.0 ), 10.0 );
}

TEST_F( _TEST_TITLE_, ToBaseReferenceWorksCorrectly ) {
    EXPECT_DOUBLE_EQ( M.to_base_reference( 3.0 ), 3.0 );
    EXPECT_DOUBLE_EQ( MM.to_base_reference( 10000.0 ), 10.0 );
    EXPECT_DOUBLE_EQ( C.to_base_reference( 0.0 ), 273.15 );
    EXPECT_DOUBLE_EQ( F.to_base_reference( 212.0 ), 373.15 );
    EXPECT_DOUBLE_EQ( FAKE.to_base_reference( 217.0 ), 373.15 );
}

TEST_F( _TEST_TITLE_, FromBaseReferenceWorksCorrectly ) {
    EXPECT_DOUBLE_EQ( M.from_base_reference( 3.0 ), 3.0 );
    EXPECT_DOUBLE_EQ( MM.from_base_reference( 10000.0 ), 10000000.0 );
    EXPECT_DOUBLE_EQ( C.from_base_reference( 0.0 ), -273.15 );
    EXPECT_DOUBLE_EQ( F.from_base_reference( 9.0 ), -443.47 );
    EXPECT_DOUBLE_EQ( FAKE.from_base_reference( 9.0 ), -438.47 );
}

TEST_F( _TEST_TITLE_, ConvertingToSameUnitGivesSameValue ) {
    EXPECT_DOUBLE_EQ( M.convert_to( testval1, M ), testval1 );
    EXPECT_DOUBLE_EQ( MM.convert_to( testval1, MM ), testval1 );
    EXPECT_DOUBLE_EQ( K.convert_to( testval1, K ), testval1 );
    EXPECT_DOUBLE_EQ( F.convert_to( testval1, F ), testval1 );
}

TEST_F( _TEST_TITLE_, ConvertingToInvalidUnitThrowsInvalidArgument ) {
    EXPECT_THROW( { M.convert_to( testval1, K ); }, InvalidConversion );
    EXPECT_THROW( { M.convert_to( testval1, F ); }, InvalidConversion );
    EXPECT_THROW( { K.convert_to( testval1, M ); }, InvalidConversion );
    EXPECT_THROW( { F.convert_to( testval1, M ); }, InvalidConversion );
}

TEST_F( _TEST_TITLE_, TestConversionsGiveCorrectValues ) {
    EXPECT_DOUBLE_EQ( M.convert_to( testval1, KM ), testval1 * 0.001 );
    EXPECT_DOUBLE_EQ( KM.convert_to( testval1, M ), testval1 * 1000.0 );
    EXPECT_DOUBLE_EQ( M.convert_to( testval1, MM ), testval1 * 1000.0 );
    EXPECT_DOUBLE_EQ( MM.convert_to( testval1, M ), testval1 * 0.001 );
    EXPECT_DOUBLE_EQ( KM.convert_to( testval1, MM ), testval1 * 1.0e6 );
    EXPECT_DOUBLE_EQ( MM.convert_to( testval1, KM ), testval1 * 1.0e-6 );

    EXPECT_DOUBLE_EQ( K.convert_to( 0.0, C ), -273.15 );
    EXPECT_DOUBLE_EQ( F.convert_to( 212.0, C ), 100.0 );
    EXPECT_DOUBLE_EQ( F.convert_to( 32.0, K ), 273.15 );
}

TEST_F( _TEST_TITLE_, ConvertingToWorksWithVectors ) {
    std::vector<double> Ftest = C.convert_to( Cvec, F );
    EXPECT_ARRAY_DOUBLE_EQ( 3, Ftest, Fvec );
    std::vector<double> Ctest = F.convert_to( Fvec, C );
    EXPECT_ARRAY_DOUBLE_EQ( 3, Ctest, Cvec );
}

/////////////////////////////////////////////////
// Tests for Units static framework

TEST_F( _TEST_TITLE_, UnitsStringConvertWorksForScalar ) {
    EXPECT_DOUBLE_EQ( Units::convert( 10.0, "km", "m" ), 10000.0 );
}

TEST_F( _TEST_TITLE_, UnitsStringConvertWorksForIterable ) {
    EXPECT_ARRAY_DOUBLE_EQ( 3, Units::convert( Cvec, "C", "F" ), Fvec );
}

TEST_F( _TEST_TITLE_, UnitsLookupWithAliasReturnsCorrectUnit ) {
    EXPECT_TRUE( Units::from_string( "C" )->equals( CELSIUS ) );
}

TEST_F( _TEST_TITLE_, UnitsLookupWithAliasReturnsSameUnit ) {
    EXPECT_TRUE( Units::from_string( "C" )->equals(
        *( Units::from_string( "Celsius" ) ) ) );
}

TEST_F( _TEST_TITLE_, CanConvertReturnsCorrectlyWithStrings ) {
    EXPECT_TRUE( Units::can_convert( "C", "F" ) );
    EXPECT_TRUE( Units::can_convert( "m", "km" ) );
    EXPECT_FALSE( Units::can_convert( "C", "m" ) );
}

///////////////////////////////////////////////////
// Tests for WithUnits<double>

TEST_F( _TEST_TITLE_, ConstructorTests ) {
    ASSERT_TRUE( s0.get_units() == nullptr );
    ASSERT_DOUBLE_EQ( s0.get(), 0.0 );

    ASSERT_TRUE( boiling.get_units()->equals( CELSIUS ) );
    ASSERT_DOUBLE_EQ( boiling.get(), 100.0 );

    ASSERT_TRUE( s1.get_units()->equals( CELSIUS ) );
    ASSERT_DOUBLE_EQ( s1.get(), 100.0 );

    // copy constructor
    WithUnits<double> s4( s0 );
    ASSERT_TRUE( s4.get_units() == nullptr );
    ASSERT_DOUBLE_EQ( s4.get(), 0.0 );
    s0.set( 50.0, CELSIUS );
    ASSERT_TRUE( s0.get_units()->equals( CELSIUS ) );
    ASSERT_DOUBLE_EQ( s0.get(), 50.0 );
    ASSERT_TRUE( s4.get_units() == nullptr );
    ASSERT_DOUBLE_EQ( s4.get(), 0.0 );

    // move assignment
    s2 = std::move( boiling );
    ASSERT_TRUE( s2.get_units()->equals( CELSIUS ) );
    ASSERT_DOUBLE_EQ( s2.get(), 100.0 );
}

TEST_F( _TEST_TITLE_, GetTests ) {
    ASSERT_DOUBLE_EQ( freezing.get(), 0.0 );
    ASSERT_TRUE( freezing.get_units()->equals( CELSIUS ) );
}

TEST_F( _TEST_TITLE_, GetAsReturnsCorrectValue ) {
    ASSERT_DOUBLE_EQ( freezing.get_as( FAHRENHEIT ), 32.0 );
    ASSERT_DOUBLE_EQ( freezing.as( "Kelvin" ).get(), 273.15 );
}

TEST_F( _TEST_TITLE_, GetAsThrowsOnInvalidConversion ) {
    EXPECT_THROW( { (void)freezing.get_as( METERS ); }, InvalidConversion );
}

TEST_F( _TEST_TITLE_, SetValueSetsCorrectValue ) {
    freezing.set( 212.0 );
    ASSERT_DOUBLE_EQ( freezing.get(), 212.0 );
}

TEST_F( _TEST_TITLE_, SetValueDoesNotChangeUnits ) {
    const Unit *u = freezing.get_units();
    freezing.set_value( 212.0 );
    ASSERT_TRUE( freezing.get_units()->equals( *u ) );
}

TEST_F( _TEST_TITLE_, SetUnitsSetsCorrectUnits ) {
    freezing.set_units( FAHRENHEIT );
    ASSERT_TRUE( freezing.get_units()->equals( FAHRENHEIT ) );
}

TEST_F( _TEST_TITLE_, SetUnitsDoesNotChangeValue ) {
    freezing.set_units( FAHRENHEIT );
    ASSERT_DOUBLE_EQ( freezing.get(), 0.0 );
}

TEST_F( _TEST_TITLE_, SetUnitsWorksWithString ) {
    freezing.set_units( "F" );
    ASSERT_TRUE( freezing.get_units()->equals( FAHRENHEIT ) );
}

TEST_F( _TEST_TITLE_, SetOverwritesBothValueAndUnits ) {
    firstLeg.set( 32.0, FAHRENHEIT );
    ASSERT_DOUBLE_EQ( firstLeg.get(), 32.0 );
    ASSERT_TRUE( firstLeg.get_units()->equals( FAHRENHEIT ) );
}

TEST_F( _TEST_TITLE_, ConvertUnitsConvertsCorrectly ) {
    freezing.convert_units( FAHRENHEIT );
    ASSERT_DOUBLE_EQ( freezing.get(), 32.0 );
}

TEST_F( _TEST_TITLE_, ConvertUnitsThrowsOnInvalidConversion ) {
    EXPECT_THROW( { freezing.convert_units( METERS ); }, InvalidConversion );
}

TEST_F( _TEST_TITLE_, EqualityOperatorIsTrueForEqual ) {
    ASSERT_TRUE( s1 == boiling );
}

TEST_F( _TEST_TITLE_, EqualityOperatorIsFalseForUnequal ) {
    ASSERT_FALSE( s1 == freezing );
}

TEST_F( _TEST_TITLE_, EqualityOperatorThrowsForNullUnits ) {
    boiling.set_units( static_cast<const Unit *>( nullptr ) );
    EXPECT_THROW( { (void)( s1 == boiling ); }, UnitsNotSet );
}

TEST_F( _TEST_TITLE_, InequalityOperatorIsTrueForUnequal ) {
    ASSERT_TRUE( freezing != boiling );
}

TEST_F( _TEST_TITLE_, InequalityOperatorIsFalseForEqual ) {
    ASSERT_FALSE( boiling != boiling );
}

TEST_F( _TEST_TITLE_, InequalityOperatorThrowsForNullUnits ) {
    boiling.set_units( static_cast<const Unit *>( nullptr ) );
    EXPECT_THROW( { (void)( freezing != boiling ); }, UnitsNotSet );
}

TEST_F( _TEST_TITLE_, GreaterThanOperatorTrueForGreater ) {
    ASSERT_TRUE( boiling > freezing );
}

TEST_F( _TEST_TITLE_, GreaterThanOperatorFalseForLess ) {
    ASSERT_FALSE( freezing > boiling );
}

TEST_F( _TEST_TITLE_, GreaterThanOperatorFalseForEqual ) {
    ASSERT_FALSE( boiling > boiling );
}

TEST_F( _TEST_TITLE_, GreaterThanOperatorThrowsOnInvalidConversion ) {
    EXPECT_THROW( { (void)( freezing > firstLeg ); }, InvalidConversion );
}

TEST_F( _TEST_TITLE_, GreaterThanOperatorThrowsOnNullUnits ) {
    boiling.set_units( static_cast<const Unit *>( nullptr ) );
    EXPECT_THROW( { (void)( boiling > freezing ); }, UnitsNotSet );
}

TEST_F( _TEST_TITLE_, LessThanOperatorFalseForGreater ) {
    ASSERT_FALSE( boiling < freezing );
}

TEST_F( _TEST_TITLE_, LessThanOperatorTrueForLesser ) {
    ASSERT_TRUE( freezing < boiling );
}

TEST_F( _TEST_TITLE_, LessThanOperatorFalseForEqual ) {
    ASSERT_FALSE( boiling < boiling );
}

TEST_F( _TEST_TITLE_, LessThanOperatorThrowsOnInvalidConversion ) {
    EXPECT_THROW( { (void)( freezing < firstLeg ); }, InvalidConversion );
}

TEST_F( _TEST_TITLE_, LessThanOperatorThrowsOnNullUnits ) {
    boiling.set_units( static_cast<const Unit *>( nullptr ) );
    EXPECT_THROW( { (void)( boiling < freezing ); }, UnitsNotSet );
}

TEST_F( _TEST_TITLE_, GreaterThanOrEqualOperatorTrueForGreater ) {
    ASSERT_TRUE( boiling >= freezing );
}

TEST_F( _TEST_TITLE_, GreaterThanOrEqualOperatorFalseForLess ) {
    ASSERT_FALSE( freezing >= boiling );
}

TEST_F( _TEST_TITLE_, GreaterThanOrEqualOperatorTrueForEqual ) {
    ASSERT_TRUE( boiling >= boiling );
}

TEST_F( _TEST_TITLE_, GreaterThanOrEqualOperatorThrowsOnInvalidConversion ) {
    EXPECT_THROW( { (void)( freezing >= firstLeg ); }, InvalidConversion );
}

TEST_F( _TEST_TITLE_, LessThanOrEqualOperatorFalseForGreater ) {
    ASSERT_FALSE( boiling <= freezing );
}

TEST_F( _TEST_TITLE_, LessThanOrEqualOperatorTrueForLesser ) {
    ASSERT_TRUE( freezing <= boiling );
}

TEST_F( _TEST_TITLE_, LessThanOrEqualOperatorTrueForEqual ) {
    ASSERT_TRUE( boiling <= boiling );
}

TEST_F( _TEST_TITLE_, LessThanOrEqualOperatorThrowsOnInvalidConversion ) {
    EXPECT_THROW( { (void)( freezing <= firstLeg ); }, InvalidConversion );
}

TEST_F( _TEST_TITLE_, NegationOperatorMakesValueNegative ) {
    ASSERT_DOUBLE_EQ( ( -boiling ).get(), -( boiling.get() ) );
}

TEST_F( _TEST_TITLE_, NegationOperatorDoesNotChangeUnits ) {
    ASSERT_TRUE(
        ( -boiling ).get_units()->equals( *( boiling.get_units() ) ) );
}

TEST_F( _TEST_TITLE_, PlusOperatorGivesCorrectSum ) {
    WithUnits<double> firstAndSecond = firstLeg + secondLeg;
    ASSERT_DOUBLE_EQ( firstAndSecond.get(), 30.0 );
}

TEST_F( _TEST_TITLE_, PlusOperatorGivesCorrectSumWithUnitConversion ) {
    WithUnits<double> secondAndThird = secondLeg + thirdLeg;
    ASSERT_DOUBLE_EQ( secondAndThird.get(), 50.0 );
}

TEST_F( _TEST_TITLE_, PlusOperatorKeepsCorrectUnitsWithUnitConversion ) {
    WithUnits<double> secondAndThird = secondLeg + thirdLeg;
    ASSERT_TRUE( secondAndThird.get_units()->equals( METERS ) );
}

TEST_F( _TEST_TITLE_, PlusOperatorChainsCorrectly ) {
    WithUnits<double> fullTrip = firstLeg + secondLeg + thirdLeg;
    ASSERT_DOUBLE_EQ( fullTrip.get(), 60.0 );
}

TEST_F( _TEST_TITLE_, PlusOperatorChainKeepsCorrectUnits ) {
    WithUnits<double> fullTrip = firstLeg + secondLeg + thirdLeg;
    ASSERT_TRUE( fullTrip.get_units()->equals( METERS ) );
}

TEST_F( _TEST_TITLE_, PlusOperatorWorksWithDouble ) {
    WithUnits<double> superHeated = boiling + 50.0;
    ASSERT_DOUBLE_EQ( superHeated.get(), 150.0 );
    ASSERT_TRUE( superHeated.get_units()->equals( CELSIUS ) );
}

TEST_F( _TEST_TITLE_, PlusOperatorThrowsOnInvalidConversion ) {
    EXPECT_THROW(
        { WithUnits<double> b = freezing + firstLeg; }, InvalidConversion );
}

TEST_F( _TEST_TITLE_, MinusOperatorGivesCorrectDifference ) {
    WithUnits<double> firstAndSecond = firstLeg - secondLeg;
    ASSERT_DOUBLE_EQ( firstAndSecond.get(), -10.0 );
}

TEST_F( _TEST_TITLE_, MinusOperatorGivesCorrectDifferenceWithUnitConversion ) {
    WithUnits<double> secondAndThird = secondLeg - thirdLeg;
    ASSERT_DOUBLE_EQ( secondAndThird.get(), -10.0 );
}

TEST_F( _TEST_TITLE_, MinusOperatorKeepsCorrectUnitsWithUnitConversion ) {
    WithUnits<double> secondAndThird = secondLeg - thirdLeg;
    ASSERT_TRUE( secondAndThird.get_units()->equals( METERS ) );
}

TEST_F( _TEST_TITLE_, MinusOperatorChainsCorrectly ) {
    WithUnits<double> fullTrip = firstLeg - secondLeg - thirdLeg;
    ASSERT_DOUBLE_EQ( fullTrip.get(), -40.0 );
}

TEST_F( _TEST_TITLE_, MinusOperatorChainKeepsCorrectUnits ) {
    WithUnits<double> fullTrip = firstLeg - secondLeg - thirdLeg;
    ASSERT_TRUE( fullTrip.get_units()->equals( METERS ) );
}

TEST_F( _TEST_TITLE_, MinusOperatorWorksWithDouble ) {
    WithUnits<double> superCooled = freezing - 50.0;
    ASSERT_DOUBLE_EQ( superCooled.get(), -50.0 );
    ASSERT_TRUE( superCooled.get_units()->equals( CELSIUS ) );
}

TEST_F( _TEST_TITLE_, MinusOperatorHandlesAffineUnitsCorrectly ) {
    WithUnits<double> warmK( 300.0, KELVIN );
    WithUnits<double> diff = warmK - freezing;
    EXPECT_DOUBLE_EQ( diff.get(), 300.0 - 273.15 );
    EXPECT_TRUE( diff.get_units()->equals( KELVIN ) );
}

TEST_F( _TEST_TITLE_, MinusOperatorThrowsOnInvalidConversion ) {
    EXPECT_THROW(
        { WithUnits<double> b = freezing - firstLeg; }, InvalidConversion );
}

TEST_F( _TEST_TITLE_, PlusEqualsOperatorGivesCorrectSum ) {
    firstLeg += secondLeg;
    ASSERT_DOUBLE_EQ( firstLeg.get(), 30.0 );
}

TEST_F( _TEST_TITLE_, PlusEqualsOperatorGivesCorrectSumWithUnitConversion ) {
    secondLeg += thirdLeg;
    ASSERT_DOUBLE_EQ( secondLeg.get(), 50.0 );
}

TEST_F( _TEST_TITLE_, PlusEqualsOperatorKeepsCorrectUnitsWithUnitConversion ) {
    secondLeg += thirdLeg;
    ASSERT_TRUE( secondLeg.get_units()->equals( METERS ) );
}

TEST_F( _TEST_TITLE_, PlusEqualsOperatorWorksWithDouble ) {
    boiling += 50.0;
    ASSERT_DOUBLE_EQ( boiling.get(), 150.0 );
    ASSERT_TRUE( boiling.get_units()->equals( CELSIUS ) );
}

TEST_F( _TEST_TITLE_, PlusEqualsOperatorThrowsOnInvalidConversion ) {
    EXPECT_THROW( { freezing += firstLeg; }, InvalidConversion );
}

TEST_F( _TEST_TITLE_, MinusEqualsOperatorGivesCorrectDifference ) {
    firstLeg -= secondLeg;
    ASSERT_DOUBLE_EQ( firstLeg.get(), -10.0 );
}

TEST_F( _TEST_TITLE_,
        MinusEqualsOperatorGivesCorrectDifferenceWithUnitConversion ) {
    secondLeg -= thirdLeg;
    ASSERT_DOUBLE_EQ( secondLeg.get(), -10.0 );
}

TEST_F( _TEST_TITLE_, MinusEqualsOperatorWorksWithDouble ) {
    freezing -= 50.0;
    ASSERT_DOUBLE_EQ( freezing.get(), -50.0 );
    ASSERT_TRUE( freezing.get_units()->equals( CELSIUS ) );
}

TEST_F( _TEST_TITLE_, MinusEqualsOperatorThrowsOnInvalidConversion ) {
    EXPECT_THROW( { freezing -= firstLeg; }, InvalidConversion );
}

TEST_F( _TEST_TITLE_, MultiplyEqualsOperatorScalesCorrectly ) {
    boiling *= 3.0;
    ASSERT_DOUBLE_EQ( boiling.get(), 300.0 );
    ASSERT_TRUE( boiling.get_units()->equals( CELSIUS ) );
}

TEST_F( _TEST_TITLE_, DivideEqualsOperatorScalesCorrectly ) {
    boiling /= 4.0;
    ASSERT_DOUBLE_EQ( boiling.get(), 25.0 );
    ASSERT_TRUE( boiling.get_units()->equals( CELSIUS ) );
}

TEST_F( _TEST_TITLE_, MultiplyOperatorScalesCorrectly ) {
    const WithUnits<double> cboil = boiling;
    WithUnits<double> temp        = cboil * 3.0;
    ASSERT_DOUBLE_EQ( temp.get(), 300.0 );
    ASSERT_TRUE( temp.get_units()->equals( CELSIUS ) );
}

TEST_F( _TEST_TITLE_, DivideOperatorScalesCorrectly ) {
    const WithUnits<double> cboil = boiling;
    WithUnits<double> temp        = cboil / 4.0;
    ASSERT_DOUBLE_EQ( temp.get(), 25.0 );
    ASSERT_TRUE( temp.get_units()->equals( CELSIUS ) );
}

///////////////////////////////////////////////////
// Tests for WithUnits::from_string() and Option A ergonomics

TEST_F( _TEST_TITLE_, FromStringParsesScalarWithAdjacentUnits ) {
    auto d = WithUnits<double>::from_string( "120km" );
    EXPECT_DOUBLE_EQ( d.get(), 120.0 );
    ASSERT_NE( d.get_units(), nullptr );
    EXPECT_TRUE( d.get_units()->equals( KILOMETERS ) );
}

TEST_F( _TEST_TITLE_, FromStringParsesScalarWithSpacedUnits ) {
    auto d = WithUnits<double>::from_string( "  120 km  " );
    EXPECT_DOUBLE_EQ( d.get(), 120.0 );
    ASSERT_NE( d.get_units(), nullptr );
    EXPECT_TRUE( d.get_units()->equals( KILOMETERS ) );
}

TEST_F( _TEST_TITLE_, FromStringParsesScalarWithoutUnits ) {
    auto d = WithUnits<double>::from_string( "42.5" );
    EXPECT_DOUBLE_EQ( d.get(), 42.5 );
    EXPECT_EQ( d.get_units(), nullptr );
}

TEST_F( _TEST_TITLE_, FromStringParsesComplexWithUnits ) {
    auto z = WithUnits<std::complex<double>>::from_string( "3+4i km" );
    EXPECT_DOUBLE_EQ( z.get().real(), 3.0 );
    EXPECT_DOUBLE_EQ( z.get().imag(), 4.0 );
    ASSERT_NE( z.get_units(), nullptr );
    EXPECT_TRUE( z.get_units()->equals( KILOMETERS ) );
    z.convert_units( METERS );
    EXPECT_DOUBLE_EQ( z.get().real(), 3000.0 );
    EXPECT_DOUBLE_EQ( z.get().imag(), 4000.0 );
}

TEST_F( _TEST_TITLE_, FromStringParsesVectorWithTrailingUnits ) {
    auto v = WithUnits<std::vector<double>>::from_string( "1 2 3 km" );
    ASSERT_EQ( v.size(), 3u );
    EXPECT_DOUBLE_EQ( v[ 0 ], 1.0 );
    EXPECT_DOUBLE_EQ( v[ 1 ], 2.0 );
    EXPECT_DOUBLE_EQ( v[ 2 ], 3.0 );
    ASSERT_NE( v.get_units(), nullptr );
    EXPECT_TRUE( v.get_units()->equals( KILOMETERS ) );
}

TEST_F( _TEST_TITLE_, FromStringParsesVectorWithMixedCompatibleUnits ) {
    auto v = WithUnits<std::vector<double>>::from_string( "1km 500m" );
    ASSERT_EQ( v.size(), 2u );
    EXPECT_DOUBLE_EQ( v[ 0 ], 1.0 );
    EXPECT_DOUBLE_EQ( v[ 1 ], 0.5 );
    ASSERT_NE( v.get_units(), nullptr );
    EXPECT_TRUE( v.get_units()->equals( KILOMETERS ) );
}

TEST_F( _TEST_TITLE_, FromStringThrowsOnEmptyOrInvalidInput ) {
    EXPECT_THROW(
        { (void)WithUnits<double>::from_string( "" ); },
        std::invalid_argument );
    EXPECT_THROW(
        { (void)WithUnits<double>::from_string( "notanumber" ); },
        std::invalid_argument );
    EXPECT_THROW(
        { (void)WithUnits<double>::from_string( "120 bogus_unit" ); },
        std::out_of_range );
}

///////////////////////////////////////////////////
// Tests for WithUnits<std::vector<double>>

TEST_F( _TEST_TITLE_, DefaultConstructorIsEmpty ) {
    ASSERT_EQ( v1.size(), 0u );
    ASSERT_TRUE( v1.empty() );
}

TEST_F( _TEST_TITLE_, ConstructorWithVectorAndUnitsObjectWorks ) {
    EXPECT_EQ( v2.size(), 10u );
    EXPECT_TRUE( v2.get_units()->equals( KILOMETERS ) );
    EXPECT_ARRAY_DOUBLE_EQ( 10, v2, kms );
}

TEST_F( _TEST_TITLE_, ConstructorFromScalarWithUnitsCreatesSingleElement ) {
    ASSERT_EQ( v4.size(), 1u );
    EXPECT_DOUBLE_EQ( v4[ 0 ], 10.0 );
    EXPECT_TRUE( v4.get_units()->equals( CELSIUS ) );
}

TEST_F( _TEST_TITLE_, VectorConvertsProperly ) {
    WithUnits<std::vector<double>> testv = v2;
    testv.convert_units( METERS );
    for (size_t i = 0; i < v2.size(); ++i) {
        EXPECT_DOUBLE_EQ( testv.at( i ), 1000.0 * v2.at( i ) );
    }
}

TEST_F( _TEST_TITLE_, VectorAtReads ) {
    WithUnits<std::vector<double>> testv = v2;
    for (size_t i = 0; i < v2.size(); ++i) {
        EXPECT_DOUBLE_EQ( testv.at( i ), kms.at( i ) );
    }
}

TEST_F( _TEST_TITLE_, VectorAtWrites ) {
    WithUnits<std::vector<double>> testv = v2;
    for (size_t i = 0; i < v2.size(); ++i) {
        testv.at( i ) *= 10.0;
    }
    for (size_t i = 0; i < v2.size(); ++i) {
        EXPECT_DOUBLE_EQ( testv.at( i ), kms.at( i ) * 10.0 );
    }
}

TEST_F( _TEST_TITLE_, VectorIndexOperatorReads ) {
    WithUnits<std::vector<double>> testv = v2;
    for (size_t i = 0; i < v2.size(); ++i) {
        EXPECT_DOUBLE_EQ( testv[ i ], kms.at( i ) );
    }
}

TEST_F( _TEST_TITLE_, VectorIndexOperatorWrites ) {
    WithUnits<std::vector<double>> testv = v2;
    for (size_t i = 0; i < v2.size(); ++i) {
        testv[ i ] *= 10.0;
    }
    for (size_t i = 0; i < v2.size(); ++i) {
        EXPECT_DOUBLE_EQ( testv[ i ], kms.at( i ) * 10.0 );
    }
}

TEST_F( _TEST_TITLE_, VectorSupportsContainerErgonomics ) {
    WithUnits<std::vector<double>> testv = v2;
    testv->push_back( 99.0 );
    EXPECT_EQ( testv.size(), 11u );
    EXPECT_DOUBLE_EQ( ( *testv ).back(), 99.0 );

    double sum = 0.0;
    for (double x : testv) {
        sum += x;
    }
    EXPECT_DOUBLE_EQ( sum, 124.0 );

    const auto& vec_ref = static_cast<const std::vector<double>&>( testv );
    EXPECT_EQ( vec_ref.size(), 11u );
}

TEST_F( _TEST_TITLE_, ToVectorMethodReturnsStdVector ) {
    WithUnits<std::vector<double>> testv = v2;
    std::vector<double> st               = testv.to_vector();
    for (size_t i = 0; i < v2.size(); ++i) {
        EXPECT_DOUBLE_EQ( testv[ i ], st[ i ] );
    }
}

///////////////////////////////////////////////////
// Individual unit-pair conversion tests

// Length: m, km, cm, mm
TEST_F( _TEST_TITLE_, Conversion_KilometersAndMeters ) {
    EXPECT_DOUBLE_EQ( KILOMETERS.convert_to( 1.0, METERS ), 1000.0 );
    EXPECT_DOUBLE_EQ( METERS.convert_to( 1.0, KILOMETERS ), 1.0e-3 );
}

TEST_F( _TEST_TITLE_, Conversion_MetersAndCentimeters ) {
    EXPECT_DOUBLE_EQ( METERS.convert_to( 1.0, CENTIMETERS ), 100.0 );
    EXPECT_DOUBLE_EQ( CENTIMETERS.convert_to( 1.0, METERS ), 0.01 );
}

TEST_F( _TEST_TITLE_, Conversion_KilometersAndCentimeters ) {
    EXPECT_DOUBLE_EQ( KILOMETERS.convert_to( 1.0, CENTIMETERS ), 1.0e5 );
    EXPECT_DOUBLE_EQ( CENTIMETERS.convert_to( 1.0, KILOMETERS ), 1.0e-5 );
}

TEST_F( _TEST_TITLE_, Conversion_CentimetersAndMillimeters ) {
    EXPECT_DOUBLE_EQ( CENTIMETERS.convert_to( 1.0, MILLIMETERS ), 10.0 );
    EXPECT_DOUBLE_EQ( MILLIMETERS.convert_to( 1.0, CENTIMETERS ), 0.1 );
}

TEST_F( _TEST_TITLE_, Conversion_KilometersAndMillimeters ) {
    EXPECT_DOUBLE_EQ( KILOMETERS.convert_to( 1.0, MILLIMETERS ), 1.0e6 );
    EXPECT_DOUBLE_EQ( MILLIMETERS.convert_to( 1.0, KILOMETERS ), 1.0e-6 );
}

TEST_F( _TEST_TITLE_, Conversion_MetersAndMillimeters ) {
    EXPECT_DOUBLE_EQ( METERS.convert_to( 1.0, MILLIMETERS ), 1.0e3 );
    EXPECT_DOUBLE_EQ( MILLIMETERS.convert_to( 1.0, METERS ), 1.0e-3 );
}

// Temperature: K, C, F
TEST_F( _TEST_TITLE_, Conversion_KelvinAndCelsius ) {
    EXPECT_DOUBLE_EQ( KELVIN.convert_to( 1.0, CELSIUS ), -272.15 );
    EXPECT_DOUBLE_EQ( CELSIUS.convert_to( 1.0, KELVIN ), 274.15 );
}

TEST_F( _TEST_TITLE_, Conversion_KelvinAndFahrenheit ) {
    EXPECT_DOUBLE_EQ( KELVIN.convert_to( 1.0, FAHRENHEIT ), -457.87 );
    EXPECT_DOUBLE_EQ( FAHRENHEIT.convert_to( 41.0, KELVIN ), 278.15 );
}

TEST_F( _TEST_TITLE_, Conversion_CelsiusAndFahrenheit ) {
    EXPECT_DOUBLE_EQ( CELSIUS.convert_to( 100.0, FAHRENHEIT ), 212.0 );
    EXPECT_DOUBLE_EQ( FAHRENHEIT.convert_to( 41.0, CELSIUS ), 5.0 );
}

// Speed: m/s, km/s
TEST_F( _TEST_TITLE_, Conversion_MetersPerSecondAndKilometersPerSecond ) {
    EXPECT_DOUBLE_EQ(
        METERS_PER_SECOND.convert_to( 1.0, KILOMETERS_PER_SECOND ), 1.0e-3 );
    EXPECT_DOUBLE_EQ(
        KILOMETERS_PER_SECOND.convert_to( 1.0, METERS_PER_SECOND ), 1000.0 );
}

// Pressure: Pa, hPa, mbar, atm
TEST_F( _TEST_TITLE_, Conversion_PascalsAndHectopascals ) {
    EXPECT_DOUBLE_EQ( PASCALS.convert_to( 1.0, HECTOPASCALS ), 0.01 );
    EXPECT_DOUBLE_EQ( HECTOPASCALS.convert_to( 1.0, PASCALS ), 100.0 );
}

TEST_F( _TEST_TITLE_, Conversion_PascalsAndMillibars ) {
    EXPECT_DOUBLE_EQ( PASCALS.convert_to( 1.0, MILLIBARS ), 0.01 );
    EXPECT_DOUBLE_EQ( MILLIBARS.convert_to( 1.0, PASCALS ), 100.0 );
}

TEST_F( _TEST_TITLE_, Conversion_HectopascalsAndMillibars ) {
    EXPECT_DOUBLE_EQ( HECTOPASCALS.convert_to( 1.0, MILLIBARS ), 1.0 );
    EXPECT_DOUBLE_EQ( MILLIBARS.convert_to( 1.0, HECTOPASCALS ), 1.0 );
}

TEST_F( _TEST_TITLE_, Conversion_PascalsAndAtmospheres ) {
    EXPECT_NEAR( PASCALS.convert_to( 1.0, ATMOSPHERES ), 0.00000986923, 1e-9 );
    EXPECT_DOUBLE_EQ( ATMOSPHERES.convert_to( 1.0, PASCALS ), 101325.0 );
}

TEST_F( _TEST_TITLE_, Conversion_HectopascalsAndAtmospheres ) {
    EXPECT_NEAR( HECTOPASCALS.convert_to( 1.0, ATMOSPHERES ), 0.000986923,
                 1e-7 );
    EXPECT_DOUBLE_EQ( ATMOSPHERES.convert_to( 1.0, HECTOPASCALS ), 1013.250 );
}

TEST_F( _TEST_TITLE_, Conversion_MillibarsAndAtmospheres ) {
    EXPECT_NEAR( MILLIBARS.convert_to( 1.0, ATMOSPHERES ), 0.000986923, 1e-7 );
    EXPECT_DOUBLE_EQ( ATMOSPHERES.convert_to( 1.0, MILLIBARS ), 1013.250 );
}

// Density: kg/m3, g/cm3
TEST_F( _TEST_TITLE_,
        Conversion_KilogramsPerCubicMeterAndGramsPerCubicCentimeter ) {
    EXPECT_DOUBLE_EQ( KILOGRAMS_PER_CUBIC_METER.convert_to(
                          1.0, GRAMS_PER_CUBIC_CENTIMETER ),
                      0.001 );
    EXPECT_DOUBLE_EQ( GRAMS_PER_CUBIC_CENTIMETER.convert_to(
                          1.0, KILOGRAMS_PER_CUBIC_METER ),
                      1000.0 );
}

// Attenuation: dB/m, dB/km, Np/m
TEST_F( _TEST_TITLE_, Conversion_DecibelsPerMeterAndDecibelsPerKilometer ) {
    EXPECT_DOUBLE_EQ(
        DECIBELS_PER_METER.convert_to( 1.0, DECIBELS_PER_KILOMETER ), 1.0e3 );
    EXPECT_DOUBLE_EQ(
        DECIBELS_PER_KILOMETER.convert_to( 1.0, DECIBELS_PER_METER ), 1.0e-3 );
}

TEST_F( _TEST_TITLE_, Conversion_DecibelsPerMeterAndNepersPerMeter ) {
    EXPECT_NEAR( DECIBELS_PER_METER.convert_to( 1.0, NEPERS_PER_METER ),
                 0.115129254650564, 1e-7 );
    EXPECT_NEAR( NEPERS_PER_METER.convert_to( 1.0, DECIBELS_PER_METER ),
                 8.685889638, 1e-7 );
}

TEST_F( _TEST_TITLE_, Conversion_DecibelsPerKilometerAndNepersPerMeter ) {
    EXPECT_NEAR( DECIBELS_PER_KILOMETER.convert_to( 1.0, NEPERS_PER_METER ),
                 0.00011512925465, 1e-11 );
    EXPECT_NEAR( NEPERS_PER_METER.convert_to( 1.0, DECIBELS_PER_KILOMETER ),
                 8685.889638, 1e-4 );
}

// Mass: kg, g
TEST_F( _TEST_TITLE_, Conversion_KilogramsAndGrams ) {
    EXPECT_DOUBLE_EQ( KILOGRAMS.convert_to( 1.0, GRAMS ), 1000.0 );
    EXPECT_DOUBLE_EQ( GRAMS.convert_to( 1.0, KILOGRAMS ), 1.0e-3 );
}

// Time: s, min, hour, day
TEST_F( _TEST_TITLE_, Conversion_SecondsAndMinutes ) {
    EXPECT_DOUBLE_EQ( MINUTES.convert_to( 1.0, SECONDS ), 60.0 );
    EXPECT_DOUBLE_EQ( SECONDS.convert_to( 120.0, MINUTES ), 2.0 );
}

TEST_F( _TEST_TITLE_, Conversion_SecondsAndHours ) {
    EXPECT_DOUBLE_EQ( HOURS.convert_to( 1.0, SECONDS ), 3600.0 );
    EXPECT_DOUBLE_EQ( SECONDS.convert_to( 1.0, HOURS ), 1.0 / 3600.0 );
}

TEST_F( _TEST_TITLE_, Conversion_SecondsAndDays ) {
    EXPECT_DOUBLE_EQ( DAYS.convert_to( 1.0, SECONDS ), 86400.0 );
    EXPECT_DOUBLE_EQ( SECONDS.convert_to( 1.0, DAYS ), 1.0 / 86400.0 );
}

TEST_F( _TEST_TITLE_, Conversion_MinutesAndHours ) {
    EXPECT_DOUBLE_EQ( HOURS.convert_to( 1.0, MINUTES ), 60.0 );
    EXPECT_DOUBLE_EQ( MINUTES.convert_to( 30.0, HOURS ), 0.5 );
}

TEST_F( _TEST_TITLE_, Conversion_MinutesAndDays ) {
    EXPECT_DOUBLE_EQ( DAYS.convert_to( 1.0, MINUTES ), 24.0 * 60.0 );
    EXPECT_DOUBLE_EQ( MINUTES.convert_to( 30.0, DAYS ), 1.0 / 48.0 );
}

TEST_F( _TEST_TITLE_, Conversion_HoursAndDays ) {
    EXPECT_DOUBLE_EQ( DAYS.convert_to( 1.0, HOURS ), 24.0 );
    EXPECT_DOUBLE_EQ( HOURS.convert_to( 72.0, DAYS ), 3.0 );
}

// Angle: rad, deg
TEST_F( _TEST_TITLE_, Conversion_DegreesAndRadians ) {
    EXPECT_DOUBLE_EQ( DEGREES.convert_to( 180.0, RADIANS ),
                      NCPA::constants::pi_v<double> );
    EXPECT_DOUBLE_EQ(
        RADIANS.convert_to( NCPA::constants::pi_v<double>, DEGREES ), 180.0 );
}

TEST_F( _TEST_TITLE_, ValidStringsAllResolveAndRespectExclusions ) {
    auto all = Units::valid_strings();
    EXPECT_FALSE( all.empty() );
    for (const auto& s : all) {
        EXPECT_NO_THROW( {
            const Unit *u = Units::from_string( s );
            EXPECT_NE( u, nullptr );
        } );
    }
    EXPECT_NE( std::find( all.begin(), all.end(), "m" ), all.end() );
    EXPECT_NE( std::find( all.begin(), all.end(), "meters per second" ),
               all.end() );
    EXPECT_NE( std::find( all.begin(), all.end(), "m/s" ), all.end() );

    auto no_spaces = Units::valid_strings( " " );
    EXPECT_LT( no_spaces.size(), all.size() );
    for (const auto& s : no_spaces) {
        EXPECT_EQ( s.find( ' ' ), std::string::npos );
        EXPECT_NO_THROW( Units::from_string( s ) );
    }
    EXPECT_EQ(
        std::find( no_spaces.begin(), no_spaces.end(), "meters per second" ),
        no_spaces.end() );
    EXPECT_NE( std::find( no_spaces.begin(), no_spaces.end(), "m/s" ),
               no_spaces.end() );

    auto no_spaces_or_slashes = Units::valid_strings( " /" );
    EXPECT_LT( no_spaces_or_slashes.size(), no_spaces.size() );
    for (const auto& s : no_spaces_or_slashes) {
        EXPECT_EQ( s.find_first_of( " /" ), std::string::npos );
    }
    EXPECT_EQ( std::find( no_spaces_or_slashes.begin(),
                          no_spaces_or_slashes.end(), "m/s" ),
               no_spaces_or_slashes.end() );
    EXPECT_NE( std::find( no_spaces_or_slashes.begin(),
                          no_spaces_or_slashes.end(), "km" ),
               no_spaces_or_slashes.end() );
}

TEST_F( _TEST_TITLE_, NonlinearLambdaUnitConversions ) {
    Unit watts( "W", { "watts" } );
    Unit milliwatts( "mW", { "milliwatts" }, &watts, 1.0e-3 );
    Unit dbw(
        "dBW", {}, &watts,
        []( double db ) { return std::pow( 10.0, db / 10.0 ); },
        []( double w ) { return 10.0 * std::log10( w ); } );

    EXPECT_DOUBLE_EQ( dbw.to_reference( 0.0 ), 1.0 );
    EXPECT_DOUBLE_EQ( dbw.to_reference( 20.0 ), 100.0 );
    EXPECT_DOUBLE_EQ( dbw.from_reference( 100.0 ), 20.0 );

    // Multi-hop conversion mixing nonlinear lambda unit and multiplicative scale unit
    EXPECT_DOUBLE_EQ( dbw.convert_to( 0.0, milliwatts ), 1000.0 );
    EXPECT_DOUBLE_EQ( milliwatts.convert_to( 1000.0, dbw ), 0.0 );
    EXPECT_NEAR( milliwatts.convert_to( 1.0, dbw ), -30.0, 1e-12 );

    // Works seamlessly with WithUnits<double> and WithUnits<std::vector<double>>
    WithUnits<double> power( 30.0, dbw );
    EXPECT_DOUBLE_EQ( power.get_as( watts ), 1000.0 );
    WithUnits<std::vector<double>> powers( { 1.0, 10.0, 100.0 }, watts );
    auto in_dbw = powers.get_as( dbw );
    ASSERT_EQ( in_dbw.size(), 3u );
    EXPECT_DOUBLE_EQ( in_dbw[ 0 ], 0.0 );
    EXPECT_DOUBLE_EQ( in_dbw[ 1 ], 10.0 );
    EXPECT_DOUBLE_EQ( in_dbw[ 2 ], 20.0 );
}

TEST_F( _TEST_TITLE_, ConstructorValidationThrowsOnInvalidArguments ) {
    Unit::conversion_fn_t id = []( double v ) { return v; };
    Unit::conversion_fn_t empty;

    EXPECT_THROW(
        ( Unit( "bad1", {}, &M, empty, id ) ), std::invalid_argument );
    EXPECT_THROW(
        ( Unit( "bad2", {}, &M, id, empty ) ), std::invalid_argument );
    EXPECT_THROW( ( Unit( "bad3", {}, &M, 0.0 ) ), std::invalid_argument );

    // Default-constructed Unit has identity conversions
    Unit def;
    EXPECT_TRUE( def.is_base_reference() );
    EXPECT_DOUBLE_EQ( def.to_reference( 42.0 ), 42.0 );
    EXPECT_DOUBLE_EQ( def.from_reference( 42.0 ), 42.0 );
}
