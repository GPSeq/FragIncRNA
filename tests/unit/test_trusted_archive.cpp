#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

namespace fs = std::filesystem;
#include "trusted_archive.hpp"
#include "test_support.hpp"

#include <gtest/gtest.h>

namespace
{

using lncrna_test::TempDir;
using lncrna_test::write_text;

std::string const archive_bytes = "verified archive bytes";

class TrustedArchiveTest : public ::testing::Test
{
protected:
    fs::path make_archive(std::string const & name)
    {
        auto const path = dir_ / name;
        write_text(path, archive_bytes);
        return path;
    }

    TempDir dir_;
};

TEST_F(TrustedArchiveTest, PinsRegularFileAndReadsThroughDescriptor)
{
    auto const path = make_archive("archive");
    TrustedArchive trusted{path};

    EXPECT_NO_THROW(trusted.check());
    EXPECT_EQ(trusted.bytes(), archive_bytes.size());

    std::ifstream pinned(trusted.pinned_path());
    std::string text;
    std::getline(pinned, text);
    EXPECT_EQ(text, archive_bytes);
}

TEST_F(TrustedArchiveTest, DetectsSameSizeEditWithRestoredMtime)
{
    auto const path = make_archive("archive");
    TrustedArchive trusted{path};
    struct stat before{};
    ASSERT_EQ(stat(path.c_str(), &before), 0);

    write_text(path, "Verified archive bytes");
    struct timespec stamps[2]{before.st_atim, before.st_mtim};
    ASSERT_EQ(utimensat(AT_FDCWD, path.c_str(), stamps, 0), 0);

    EXPECT_THROW(trusted.check(), std::runtime_error);
}

TEST_F(TrustedArchiveTest, DetectsTruncation)
{
    auto const path = make_archive("archive");
    TrustedArchive trusted{path};

    fs::resize_file(path, 3);

    EXPECT_THROW(trusted.check(), std::runtime_error);
}

TEST_F(TrustedArchiveTest, DetectsReplacementByRename)
{
    auto const path = make_archive("archive");
    TrustedArchive trusted{path};

    auto const replacement = make_archive("replacement");
    fs::rename(replacement, path);

    EXPECT_THROW(trusted.check(), std::runtime_error);
}

TEST_F(TrustedArchiveTest, DetectsReplacementBySymlink)
{
    auto const path = make_archive("archive");
    TrustedArchive trusted{path};

    auto const original = dir_ / "original";
    fs::rename(path, original);
    fs::create_symlink(original, path);

    EXPECT_THROW(trusted.check(), std::runtime_error);
}

TEST_F(TrustedArchiveTest, RefusesSymlinks)
{
    auto const target = make_archive("archive");
    auto const link = dir_ / "symlink";
    fs::create_symlink(target, link);

    EXPECT_THROW(TrustedArchive{link}, std::runtime_error);
}

TEST_F(TrustedArchiveTest, RefusesNonRegularFiles)
{
    auto const fifo = dir_ / "fifo";
    ASSERT_EQ(mkfifo(fifo.c_str(), 0600), 0);

    EXPECT_THROW(TrustedArchive{fifo}, std::runtime_error);
}

TEST_F(TrustedArchiveTest, RefusesMissingFiles)
{
    EXPECT_THROW(TrustedArchive{dir_ / "missing"}, std::runtime_error);
}

} // namespace
