#include "bloom_sizing.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <stdexcept>

namespace
{

using fraglncrna::planned_bin_bits;
using fraglncrna::planned_index_bytes;
using fraglncrna::union_bound;
using fraglncrna::union_independent;

constexpr double nan = std::numeric_limits<double>::quiet_NaN();
constexpr double inf = std::numeric_limits<double>::infinity();
constexpr std::size_t size_max = std::numeric_limits<std::size_t>::max();

TEST(UnionIndependentTest, HandlesDegenerateInputs)
{
    EXPECT_EQ(union_independent(0, 1), 0.0);
    EXPECT_EQ(union_independent(100, 0), 0.0);
    EXPECT_EQ(union_independent(100, 1), 1.0);
}

TEST(UnionIndependentTest, MatchesClosedForm)
{
    EXPECT_NEAR(union_independent(1, 0.01), 0.01, 1e-16);
    EXPECT_NEAR(union_independent(2, 0.5), 0.75, 1e-15);
    EXPECT_NEAR(union_independent(10, 0.1), 1.0 - std::pow(0.9, 10), 1e-15);
}

TEST(UnionIndependentTest, StaysAccurateForTinyProbabilities)
{
    EXPECT_NEAR(union_independent(1000000000, 1e-20), 1e-11, 1e-20);
}

TEST(UnionIndependentTest, SaturatesForHugeBinCounts)
{
    EXPECT_EQ(union_independent(size_max, 0.01), 1.0);
}

TEST(UnionIndependentTest, RejectsInvalidProbabilities)
{
    for (double const p : {nan, inf, -inf, -0.1, 1.1})
        EXPECT_THROW((void) union_independent(10, p), std::runtime_error) << "p=" << p;
}

TEST(UnionBoundTest, ScalesLinearlyUntilSaturation)
{
    EXPECT_DOUBLE_EQ(union_bound(0, 0.5), 0.0);
    EXPECT_DOUBLE_EQ(union_bound(10, 0.01), 0.1);
    EXPECT_DOUBLE_EQ(union_bound(100, 0.01), 1.0);
    EXPECT_DOUBLE_EQ(union_bound(1000, 0.01), 1.0);
}

TEST(UnionBoundTest, RejectsInvalidProbabilities)
{
    for (double const p : {nan, inf, -0.1, 1.1})
        EXPECT_THROW((void) union_bound(10, p), std::runtime_error) << "p=" << p;
}

TEST(PlannedBinBitsTest, MatchesReferenceSizing)
{
    EXPECT_EQ(planned_bin_bits(80000, 3, 0.01), 989134u);
}

TEST(PlannedBinBitsTest, NeverReturnsLessThanMinimum)
{
    EXPECT_EQ(planned_bin_bits(0, 3, 0.01), 1024u);
    EXPECT_EQ(planned_bin_bits(1, 1, 0.5), 1024u);
}

TEST(PlannedBinBitsTest, AcceptsBoundarySettings)
{
    EXPECT_GT(planned_bin_bits(1000, 1, 0.01), 1024u);
    EXPECT_GT(planned_bin_bits(1000, 5, 0.01), 1024u);
    EXPECT_GE(planned_bin_bits(1000, 3, 0.5), 1024u);
}

TEST(PlannedBinBitsTest, RejectsInvalidSettings)
{
    EXPECT_THROW((void) planned_bin_bits(10, 0, 0.01), std::runtime_error);
    EXPECT_THROW((void) planned_bin_bits(10, 6, 0.01), std::runtime_error);
    EXPECT_THROW((void) planned_bin_bits(10, 3, 0.0), std::runtime_error);
    EXPECT_THROW((void) planned_bin_bits(10, 3, -0.1), std::runtime_error);
    EXPECT_THROW((void) planned_bin_bits(10, 3, 0.51), std::runtime_error);
    EXPECT_THROW((void) planned_bin_bits(10, 3, nan), std::runtime_error);
    EXPECT_THROW((void) planned_bin_bits(10, 3, inf), std::runtime_error);
}

TEST(PlannedBinBitsTest, RejectsOverflowingSizes)
{
    EXPECT_THROW((void) planned_bin_bits(80000, 1, std::numeric_limits<double>::denorm_min()), std::runtime_error);
    EXPECT_THROW((void) planned_bin_bits(size_max, 5, 1e-10), std::runtime_error);
}

TEST(PlannedIndexBytesTest, RoundsBinsUpToWholeWords)
{
    EXPECT_EQ(planned_index_bytes(0, 1024), 8192u);
    EXPECT_EQ(planned_index_bytes(1, 1024), 8192u);
    EXPECT_EQ(planned_index_bytes(64, 1024), 8192u);
    EXPECT_EQ(planned_index_bytes(65, 1024), 16384u);
}

TEST(PlannedIndexBytesTest, RejectsOverflow)
{
    EXPECT_THROW((void) planned_index_bytes(size_max, 1024), std::runtime_error);
    EXPECT_THROW((void) planned_index_bytes(size_max - 63, size_max / 8), std::runtime_error);
    EXPECT_THROW((void) planned_index_bytes(128, size_max / 8), std::runtime_error);
}

} // namespace
