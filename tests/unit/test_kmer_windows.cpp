#include "kmer_windows.hpp"

#include <gtest/gtest.h>

#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{

using fraglncrna::dna_code;
using fraglncrna::DnaWindow;
using fraglncrna::RollingDnaWindow;

std::vector<std::optional<DnaWindow>> push_all(RollingDnaWindow & maker, std::string const & text)
{
    std::vector<std::optional<DnaWindow>> windows;
    for (char const c : text)
        windows.push_back(maker.push(c));
    return windows;
}

std::uint64_t encode(std::string const & text)
{
    std::uint64_t value = 0;
    for (char const c : text)
        value = (value << 2) | static_cast<std::uint64_t>(dna_code(c));
    return value;
}

TEST(DnaCodeTest, MapsNucleotidesCaseInsensitively)
{
    EXPECT_EQ(dna_code('A'), 0);
    EXPECT_EQ(dna_code('a'), 0);
    EXPECT_EQ(dna_code('C'), 1);
    EXPECT_EQ(dna_code('c'), 1);
    EXPECT_EQ(dna_code('G'), 2);
    EXPECT_EQ(dna_code('g'), 2);
    EXPECT_EQ(dna_code('T'), 3);
    EXPECT_EQ(dna_code('t'), 3);
}

TEST(DnaCodeTest, RejectsNonNucleotideCharacters)
{
    for (char const c : std::string{"NnURYX-.* \n"})
        EXPECT_EQ(dna_code(c), -1) << "character '" << c << "'";
}

TEST(DnaWindowTest, CanonicalIsMinimumOfBothStrands)
{
    EXPECT_EQ((DnaWindow{5, 9, true}).canonical(), 5u);
    EXPECT_EQ((DnaWindow{9, 5, true}).canonical(), 5u);
}

TEST(RollingDnaWindowTest, RejectsInvalidKmerSizes)
{
    EXPECT_THROW(RollingDnaWindow{0}, std::invalid_argument);
    EXPECT_THROW(RollingDnaWindow{33}, std::invalid_argument);
    EXPECT_NO_THROW(RollingDnaWindow{1});
    EXPECT_NO_THROW(RollingDnaWindow{32});
}

TEST(RollingDnaWindowTest, EmitsFirstWindowAfterKBases)
{
    RollingDnaWindow maker{4};

    auto const windows = push_all(maker, "ACGTA");

    EXPECT_FALSE(windows[0]);
    EXPECT_FALSE(windows[1]);
    EXPECT_FALSE(windows[2]);
    ASSERT_TRUE(windows[3]);
    ASSERT_TRUE(windows[4]);
    EXPECT_TRUE(windows[3]->valid);
    EXPECT_TRUE(windows[4]->valid);
}

TEST(RollingDnaWindowTest, EncodesForwardAndReverseComplementStrands)
{
    RollingDnaWindow maker{4};

    auto const windows = push_all(maker, "AACGTT");

    ASSERT_TRUE(windows[3]);
    EXPECT_EQ(windows[3]->forward, encode("AACG"));
    EXPECT_EQ(windows[3]->reverse, encode("CGTT"));
    EXPECT_EQ(windows[3]->canonical(), encode("AACG"));

    ASSERT_TRUE(windows[4]);
    EXPECT_EQ(windows[4]->forward, encode("ACGT"));
    EXPECT_EQ(windows[4]->reverse, encode("ACGT")); // palindrome

    ASSERT_TRUE(windows[5]);
    EXPECT_EQ(windows[5]->forward, encode("CGTT"));
    EXPECT_EQ(windows[5]->reverse, encode("AACG"));
    EXPECT_EQ(windows[5]->canonical(), windows[3]->canonical());
}

TEST(RollingDnaWindowTest, TreatsLowercaseLikeUppercase)
{
    RollingDnaWindow upper{5};
    RollingDnaWindow lower{5};

    auto const a = push_all(upper, "ACGTTGCA");
    auto const b = push_all(lower, "acgttgca");

    for (std::size_t i = 4; i < a.size(); ++i)
    {
        ASSERT_TRUE(a[i] && b[i]);
        EXPECT_EQ(a[i]->forward, b[i]->forward);
        EXPECT_EQ(a[i]->reverse, b[i]->reverse);
    }
}

TEST(RollingDnaWindowTest, AmbiguousBaseInvalidatesEveryOverlappingWindow)
{
    RollingDnaWindow maker{3};

    auto const windows = push_all(maker, "ACNGTAC");

    // Windows ending at positions 2..4 contain the N at position 2.
    ASSERT_TRUE(windows[2] && windows[3] && windows[4]);
    EXPECT_FALSE(windows[2]->valid);
    EXPECT_FALSE(windows[3]->valid);
    EXPECT_FALSE(windows[4]->valid);

    ASSERT_TRUE(windows[5] && windows[6]);
    EXPECT_TRUE(windows[5]->valid);
    EXPECT_EQ(windows[5]->forward, encode("GTA"));
    EXPECT_TRUE(windows[6]->valid);
    EXPECT_EQ(windows[6]->forward, encode("TAC"));
}

TEST(RollingDnaWindowTest, ResetStartsAFreshWindow)
{
    RollingDnaWindow maker{3};
    (void) push_all(maker, "ACN");

    maker.reset();

    auto const windows = push_all(maker, "GTA");
    EXPECT_FALSE(windows[0]);
    EXPECT_FALSE(windows[1]);
    ASSERT_TRUE(windows[2]);
    EXPECT_TRUE(windows[2]->valid);
    EXPECT_EQ(windows[2]->forward, encode("GTA"));
    EXPECT_EQ(windows[2]->reverse, encode("TAC"));
}

TEST(RollingDnaWindowTest, SupportsSingleBaseWindows)
{
    RollingDnaWindow maker{1};

    auto const windows = push_all(maker, "GN");

    ASSERT_TRUE(windows[0] && windows[1]);
    EXPECT_TRUE(windows[0]->valid);
    EXPECT_EQ(windows[0]->forward, encode("G"));
    EXPECT_EQ(windows[0]->reverse, encode("C"));
    EXPECT_FALSE(windows[1]->valid);
}

TEST(RollingDnaWindowTest, SupportsFullWidthThirtyTwoMers)
{
    RollingDnaWindow maker{32};
    std::string const kmer = std::string(31, 'T') + 'G';

    auto const windows = push_all(maker, kmer + "N");

    for (std::size_t i = 0; i < 31; ++i)
        EXPECT_FALSE(windows[i]) << "position " << i;
    ASSERT_TRUE(windows[31]);
    EXPECT_TRUE(windows[31]->valid);
    EXPECT_EQ(windows[31]->forward, encode(kmer));
    EXPECT_EQ(windows[31]->reverse, encode("C" + std::string(31, 'A')));
    ASSERT_TRUE(windows[32]);
    EXPECT_FALSE(windows[32]->valid);
}

} // namespace
