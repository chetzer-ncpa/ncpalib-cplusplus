#include "NCPA/logging.hpp"
#include "NCPA/gtest.hpp"

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <gtest/gtest-spi.h>

#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>

using namespace testing;
using namespace std;
using NCPA::logging::log_level_t;
using NCPA::logging::logger;

#define _TEST_TITLE_ NCPALoggingLibraryTest

class _TEST_TITLE_ : public ::testing::Test {
    protected:
        void SetUp() override {
            logger.set_output( std::cout )
                .set_level( NCPA::logging::default_level() );
        }

        void TearDown() override {
            logger.set_output( std::cout )
                .set_level( NCPA::logging::default_level() );
        }
};

TEST_F( _TEST_TITLE_, LoggingToStdoutWorks ) {
    testing::internal::CaptureStdout();
    logger << log_level_t::ERROR << "The test passed if you can see this";
    std::string output = testing::internal::GetCapturedStdout();
    EXPECT_EQ( output, "The test passed if you can see this" );
}

TEST_F( _TEST_TITLE_, LoggingToStreamWorks ) {
    std::ostringstream oss;
    logger.set_output( oss ).set_level( log_level_t::DEBUG );
    logger << log_level_t::DEBUG << "This is a test";
    EXPECT_EQ( oss.str(), "This is a test" );
}

TEST_F( _TEST_TITLE_, ChangingLogLevelsWorks ) {
    std::ostringstream oss;
    logger.set_output( oss ).set_level( log_level_t::INFO );
    logger << log_level_t::DEBUG << "This is a test";
    EXPECT_EQ( oss.str(), "" );
    logger << log_level_t::INFO << "This is a test";
    EXPECT_EQ( oss.str(), "This is a test" );
}

TEST_F( _TEST_TITLE_, NewlineAndManipulatorsWork ) {
    std::ostringstream oss;
    logger.set_output( oss ).set_level( log_level_t::DEBUG );
    logger << log_level_t::DEBUG << "This is a test " << std::hex << 255
           << std::dec << std::endl;
    EXPECT_EQ( oss.str(), "This is a test ff\n" );
}

TEST_F( _TEST_TITLE_, LoggingToFileWorks ) {
    std::filesystem::path logpath
        = std::filesystem::temp_directory_path() / "ncpa_testlog.log";
    std::filesystem::remove( logpath );

    logger.set_output( logpath.string() ).set_level( log_level_t::DEBUG );
    logger << log_level_t::ERROR << "This is a test" << std::endl;
    logger.flush();
    logger.set_output( std::cout );

    std::ifstream infile( logpath );
    std::string logline;
    std::getline( infile, logline );
    EXPECT_EQ( logline, "This is a test" );

    std::filesystem::remove( logpath );
}

TEST_F( _TEST_TITLE_, SingletonReferenceMatchesAcrossLookups ) {
    EXPECT_EQ( &logger, &NCPA::logging::Logger::logger() );
}
