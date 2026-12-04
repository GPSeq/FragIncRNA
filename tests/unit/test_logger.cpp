#include "logger.hpp"
#include "test_support.hpp"

#include <gtest/gtest.h>

#include <regex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

namespace
{

using lncrna_test::read_text;
using lncrna_test::TempDir;

std::vector<std::string> split_lines(std::string const & text)
{
    std::vector<std::string> lines;
    std::istringstream in(text);
    for (std::string line; std::getline(in, line);)
        lines.push_back(line);
    return lines;
}

class LoggerTest : public ::testing::Test
{
protected:
    // Re-initialising with an unopenable path closes (and flushes) the current log file.
    void TearDown() override
    {
        close_log();
    }

    void close_log()
    {
        Logger::init((dir_ / "missing_dir" / "closed.log").string());
    }

    TempDir dir_;
};

TEST_F(LoggerTest, WritesTimestampedEntriesForEachLevel)
{
    auto const log_path = dir_ / "run.log";
    Logger::init(log_path.string());

    Logger::info("first message");
    Logger::warn("second message");
    Logger::error("third message");
    close_log();

    auto const lines = split_lines(read_text(log_path));
    ASSERT_EQ(lines.size(), 3u);

    EXPECT_TRUE(std::regex_match(lines[0], std::regex{R"(\[INFO\] \d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2} first message)"}))
        << lines[0];
    EXPECT_TRUE(std::regex_match(lines[1], std::regex{R"(\[WARN\] \d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2} second message)"}))
        << lines[1];
    EXPECT_TRUE(std::regex_match(lines[2], std::regex{R"(\[ERROR\] \d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2} third message)"}))
        << lines[2];
}

TEST_F(LoggerTest, ReinitTruncatesAndSwitchesFile)
{
    auto const first_path = dir_ / "first.log";
    auto const second_path = dir_ / "second.log";

    lncrna_test::write_text(first_path, "stale content\n");
    Logger::init(first_path.string());
    Logger::info("to first");

    Logger::init(second_path.string());
    Logger::info("to second");
    close_log();

    auto const first = read_text(first_path);
    auto const second = read_text(second_path);
    EXPECT_EQ(first.find("stale content"), std::string::npos);
    EXPECT_NE(first.find("to first"), std::string::npos);
    EXPECT_EQ(first.find("to second"), std::string::npos);
    EXPECT_NE(second.find("to second"), std::string::npos);
}

TEST_F(LoggerTest, DropsMessagesWhenLogFileCannotBeOpened)
{
    auto const unopenable = dir_ / "missing_dir" / "run.log";
    Logger::init(unopenable.string());

    EXPECT_NO_THROW(Logger::info("dropped"));
    EXPECT_NO_THROW(Logger::warn("dropped"));
    EXPECT_NO_THROW(Logger::error("dropped"));
    EXPECT_FALSE(std::filesystem::exists(unopenable));
}

TEST_F(LoggerTest, SerialisesConcurrentWriters)
{
    auto const log_path = dir_ / "concurrent.log";
    Logger::init(log_path.string());

    constexpr int thread_count = 4;
    constexpr int messages_per_thread = 50;
    std::vector<std::thread> threads;
    for (int t = 0; t < thread_count; ++t)
        threads.emplace_back([t] {
            for (int i = 0; i < messages_per_thread; ++i)
                Logger::info("thread " + std::to_string(t) + " message " + std::to_string(i));
        });
    for (auto & thread : threads)
        thread.join();
    close_log();

    auto const lines = split_lines(read_text(log_path));
    ASSERT_EQ(lines.size(), static_cast<std::size_t>(thread_count * messages_per_thread));
    std::regex const pattern{R"(\[INFO\] \d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2} thread \d message \d+)"};
    for (auto const & line : lines)
        EXPECT_TRUE(std::regex_match(line, pattern)) << line;
}

TEST(LoggerStdoutTest, PrintsWithoutNewlineByDefault)
{
    ::testing::internal::CaptureStdout();
    Logger::print_stdout("progress");
    EXPECT_EQ(::testing::internal::GetCapturedStdout(), "progress");
}

TEST(LoggerStdoutTest, AppendsNewlineWhenRequested)
{
    ::testing::internal::CaptureStdout();
    Logger::print_stdout("done", true);
    Logger::print_stdout("", true);
    EXPECT_EQ(::testing::internal::GetCapturedStdout(), "done\n\n");
}

} // namespace
