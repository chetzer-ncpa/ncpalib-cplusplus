#include "NCPA/strings.hpp"
#include "NCPA/gtest.hpp"

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <gtest/gtest-spi.h>

#include <string>
#include <vector>

using namespace testing;
using namespace NCPA::strings;
using namespace std;

class NCPAStringsLibraryTest : public ::testing::Test {
    protected:
        void SetUp() override {  // define stuff here
            token_string = "  This is a multi-word string.";
            expected_tokens = { "This", "is", "a", "multi-word", "string."} ;
            mixed = "ThiS TExt Is miXeD CasE";
            lower = "this text is mixed case";
            upper = "THIS TEXT IS MIXED CASE";
        }  // void TearDown() override {}

        // declare stuff here
        std::string token_string, mixed, lower, upper;
        vector<std::string> expected_tokens;
        
};

TEST_F( NCPAStringsLibraryTest, DeblankRemovesFromFront ) {
    EXPECT_EQ( deblank( "     Test string"), "Test string" );
}

TEST_F( NCPAStringsLibraryTest, DeblankRemovesFromBack ) {
    EXPECT_EQ( deblank( "Test string        "), "Test string" );
}

TEST_F( NCPAStringsLibraryTest, DeblankRemovesFromFrontAndBack ) {
    EXPECT_EQ( deblank( "   Test string        "), "Test string" );
}

TEST_F( NCPAStringsLibraryTest, WhitespaceRedefineableForDeblank) {
    EXPECT_EQ( deblank( "   Test string        ", "."), "   Test string        " );
    EXPECT_EQ( deblank( "......Test string...", "."), "Test string" );
}

TEST_F( NCPAStringsLibraryTest, StringsSplitOnWhitespace) {
    vector<string> tokens = split( token_string );
    EXPECT_ARRAY_EQ( 5, tokens, expected_tokens );
}

TEST_F( NCPAStringsLibraryTest, StringsSplitOnCustomCharacters ) {
    vector<string> tokens = split( token_string, " \t\n\r." );
    expected_tokens[ 4 ] = "string";
    EXPECT_ARRAY_EQ( 5, tokens, expected_tokens );
}

TEST_F( NCPAStringsLibraryTest, TimeAsStringWorksAsExpected ) {
    EXPECT_EQ( time_as_string( 0.0 ), "1970-01-01T00:00:00.000Z" );
    EXPECT_EQ( time_as_string( -0.5 ), "1969-12-31T23:59:59.500Z" );
    EXPECT_EQ( time_as_string( 59.9999 ), "1970-01-01T00:01:00.000Z" );
}

TEST_F( NCPAStringsLibraryTest, StartsEndsAndEqualsUpToWork ) {
    EXPECT_TRUE( starts_with( "foobar", "foo" ) );
    EXPECT_FALSE( starts_with( "foo", "foobar" ) );
    EXPECT_TRUE( ends_with( "foobar", "bar" ) );
    EXPECT_FALSE( ends_with( "bar", "foobar" ) );
    EXPECT_TRUE( equals_up_to( "foobar", "foobaz", 3 ) );
    EXPECT_FALSE( equals_up_to( "fo", "fo", 3 ) );
}

TEST_F( NCPAStringsLibraryTest, JoinAndEscapeRegexWork ) {
    EXPECT_EQ( join( {} ), "" );
    EXPECT_EQ( join( { "a", "b", "c" }, ", " ), "a, b, c" );
    EXPECT_EQ( escape_regex( "a.b[c] d" ), R"(a\.b\[c\]\ d)" );
}

TEST_F( NCPAStringsLibraryTest, SmartDecimalHandlesEdgeCases ) {
    EXPECT_EQ( smart_decimal( 0.0 ), "0" );
    EXPECT_EQ( smart_decimal( 4.2 ), "4.2" );
    EXPECT_EQ( smart_decimal( -4.2 ), "-4.2" );
}

TEST_F( NCPAStringsLibraryTest, ToLowerWorks ) {
    EXPECT_EQ( to_lower( mixed ), lower );
}

TEST_F( NCPAStringsLibraryTest, ToUpperWorks ) {
    EXPECT_EQ( to_upper( mixed ), upper );
}