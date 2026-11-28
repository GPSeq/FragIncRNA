#include "reference_index.hpp"
#include "kmer_windows.hpp"
#include "test_support.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include <cereal/archives/binary.hpp>

namespace
{

namespace fs = std::filesystem;

using lncrna_test::make_sequence;
using lncrna_test::make_sequences;
using lncrna_test::TempDir;

Config ibf_config(std::size_t kmer_size, bool multi_indexing = false)
{
    Config cfg;
    cfg.kmer_size = kmer_size;
    cfg.ibf.hash_functions = 2;
    cfg.ibf.fpr = 0.001;
    cfg.ibf.multi_indexing = multi_indexing;
    return cfg;
}

std::string expect_runtime_error(auto && action)
{
    try
    {
        action();
    }
    catch (std::runtime_error const & ex)
    {
        return ex.what();
    }
    ADD_FAILURE() << "Expected std::runtime_error";
    return {};
}

std::string reverse_complement(std::string const & text)
{
    std::string out(text.rbegin(), text.rend());
    for (auto & c : out)
    {
        switch (c)
        {
            case 'A': c = 'T'; break;
            case 'C': c = 'G'; break;
            case 'G': c = 'C'; break;
            case 'T': c = 'A'; break;
            default: break;
        }
    }
    return out;
}

template <typename sequence_t>
class ReferenceIndexTest : public ::testing::Test
{
protected:
    using Index = ReferenceIndex<sequence_t>;

    static std::vector<sequence_t> fragments(std::vector<std::string> const & texts)
    {
        return make_sequences<sequence_t>(texts);
    }

    static std::vector<std::size_t> hits(Index const & index, std::string const & query)
    {
        return index.count_query_kmer_hits(make_sequence<sequence_t>(query));
    }

    TempDir dir_;
};

using Alphabets = ::testing::Types<seqan3::dna5_vector, seqan3::dna4_vector>;
TYPED_TEST_SUITE(ReferenceIndexTest, Alphabets);

TYPED_TEST(ReferenceIndexTest, ExposesNameAndOneBinPerFragment)
{
    auto const cfg = ibf_config(3);
    typename TestFixture::Index index{"ref", this->fragments({"ACGTA", "CGTAC", "GTACC"}), cfg};

    EXPECT_EQ(index.ref_name(), "ref");
    EXPECT_EQ(index.bin_count(), 3u);
    EXPECT_EQ(index.index_file_suffix(), ".ibf");
}

TYPED_TEST(ReferenceIndexTest, RejectsEmptyFragmentList)
{
    auto const cfg = ibf_config(3);

    auto const message = expect_runtime_error([&] { (void) typename TestFixture::Index{"empty", {}, cfg}; });

    EXPECT_NE(message.find("No fragments supplied for reference 'empty'"), std::string::npos);
}

TYPED_TEST(ReferenceIndexTest, RejectsKmerLongerThanEveryFragment)
{
    for (bool const multi : {false, true})
    {
        auto const cfg = ibf_config(6, multi);

        auto const message =
            expect_runtime_error([&] { (void) typename TestFixture::Index{"short", this->fragments({"ACGT"}), cfg}; });

        EXPECT_NE(message.find("kmer_size must be > 0 and <= maximum fragment length for reference 'short'"),
                  std::string::npos)
            << "multi_indexing=" << multi;
    }
}

TYPED_TEST(ReferenceIndexTest, RejectsZeroKmerSize)
{
    for (bool const multi : {false, true})
    {
        auto const cfg = ibf_config(0, multi);

        auto const message =
            expect_runtime_error([&] { (void) typename TestFixture::Index{"zero", this->fragments({"ACGT"}), cfg}; });

        EXPECT_NE(message.find("kmer_size must be > 0"), std::string::npos) << "multi_indexing=" << multi;
    }
}

TYPED_TEST(ReferenceIndexTest, FindsEveryIndexedKmerExactlyOnce)
{
    auto const cfg = ibf_config(3);
    typename TestFixture::Index index{"ref", this->fragments({"ACGTA", "TTAAC"}), cfg};

    EXPECT_EQ(this->hits(index, "ACGTA"), (std::vector<std::size_t>{1, 1, 1}));
    EXPECT_EQ(this->hits(index, "TTAAC"), (std::vector<std::size_t>{1, 1, 1}));
}

TYPED_TEST(ReferenceIndexTest, CountsKmerSharedByMultipleBins)
{
    auto const cfg = ibf_config(4);
    typename TestFixture::Index index{"ref", this->fragments({"ACGTAC", "GGACGT", "ACGTTT"}), cfg};

    auto const counts = this->hits(index, "ACGT");

    ASSERT_EQ(counts.size(), 1u);
    EXPECT_EQ(counts[0], 3u);
}

TYPED_TEST(ReferenceIndexTest, MatchesReverseComplementThroughCanonicalKmers)
{
    std::string const reference = "AACCGGTTACGATC";
    auto const cfg = ibf_config(5);
    typename TestFixture::Index index{"ref", this->fragments({reference}), cfg};

    auto const forward = this->hits(index, reference);
    auto const reverse = this->hits(index, reverse_complement(reference));

    ASSERT_EQ(forward.size(), reference.size() - 4);
    EXPECT_TRUE(std::ranges::all_of(forward, [](auto count) { return count == 1; }));
    EXPECT_TRUE(std::ranges::all_of(reverse, [](auto count) { return count == 1; }));
}

TYPED_TEST(ReferenceIndexTest, ReturnsNoCountsForQueryShorterThanKmer)
{
    auto const cfg = ibf_config(5);

    typename TestFixture::Index flat{"ref", this->fragments({"ACGTACGT"}), cfg};
    EXPECT_TRUE(this->hits(flat, "ACGT").empty());

    auto const multi_cfg = ibf_config(5, true);
    typename TestFixture::Index multi{"ref", this->fragments({"ACGTACGT"}), multi_cfg};
    EXPECT_TRUE(this->hits(multi, "ACGT").empty());
}

TYPED_TEST(ReferenceIndexTest, ReportsUnmatchedKmersAsZero)
{
    auto const cfg = ibf_config(6);
    typename TestFixture::Index index{"ref", this->fragments({"AAAAAAAAAA"}), cfg};

    auto const counts = this->hits(index, "ACGTCAGTCAGCAT");

    ASSERT_EQ(counts.size(), 9u);
    EXPECT_TRUE(std::ranges::all_of(counts, [](auto count) { return count == 0; }));
}

TYPED_TEST(ReferenceIndexTest, DegenerateFalsePositiveRateStillIndexesAllKmers)
{
    auto cfg = ibf_config(3);
    cfg.ibf.hash_functions = 1;
    cfg.ibf.fpr = 1.0;
    typename TestFixture::Index index{"ref", this->fragments({"ACGTA"}), cfg};

    EXPECT_EQ(this->hits(index, "ACGTA"), (std::vector<std::size_t>{1, 1, 1}));
}

TYPED_TEST(ReferenceIndexTest, SingleIndexSerialisesToOnePath)
{
    auto const cfg = ibf_config(3);
    typename TestFixture::Index index{"ref", this->fragments({"ACGTA", "TTAAC"}), cfg};
    auto const base_path = this->dir_ / "ref.ibf";

    EXPECT_EQ(index.index_file_paths(base_path), (std::vector<fs::path>{base_path}));

    index.store_to(base_path);
    ASSERT_TRUE(fs::exists(base_path));

    seqan3::interleaved_bloom_filter<> restored;
    {
        std::ifstream is(base_path, std::ios::binary);
        cereal::BinaryInputArchive archive(is);
        archive(restored);
    }
    EXPECT_EQ(restored.bin_count(), 2u);

    fraglncrna::RollingDnaWindow window{3};
    (void) window.push('A');
    (void) window.push('C');
    auto const kmer = window.push('G');
    ASSERT_TRUE(kmer && kmer->valid);
    auto agent = restored.membership_agent();
    auto const & membership = agent.bulk_contains(kmer->canonical());
    EXPECT_TRUE(membership[0]);
    EXPECT_FALSE(membership[1]);
}

TYPED_TEST(ReferenceIndexTest, StoreFailsForUnwritablePath)
{
    for (bool const multi : {false, true})
    {
        auto const cfg = ibf_config(3, multi);
        typename TestFixture::Index index{"ref", this->fragments({"ACGTA"}), cfg};
        auto const target = this->dir_ / "missing_dir" / "ref.ibf";

        auto const message = expect_runtime_error([&] { index.store_to(target); });

        EXPECT_NE(message.find("Failed to open index output file"), std::string::npos) << "multi_indexing=" << multi;
    }
}

TYPED_TEST(ReferenceIndexTest, MultiIndexWritesOneFilePerFragment)
{
    auto const cfg = ibf_config(3, true);
    typename TestFixture::Index index{"ref", this->fragments({"ACGTACGT", "TTTACGTA"}), cfg};
    auto const base_path = this->dir_ / "ref.ibf";

    auto const paths = index.index_file_paths(base_path);

    EXPECT_EQ(paths, (std::vector<fs::path>{this->dir_ / "ref_multi_0.ibf", this->dir_ / "ref_multi_1.ibf"}));

    index.store_to(base_path);
    for (auto const & path : paths)
        EXPECT_TRUE(fs::exists(path)) << path;
    EXPECT_FALSE(fs::exists(base_path));
}

TYPED_TEST(ReferenceIndexTest, MultiIndexSumsHitsAcrossFragments)
{
    auto const cfg = ibf_config(3, true);
    typename TestFixture::Index index{"ref", this->fragments({"ACGTACGT", "TTTACGTA"}), cfg};

    auto const counts = this->hits(index, "ACGTAC");

    ASSERT_EQ(counts.size(), 4u);
    EXPECT_GE(counts[0], 2u); // ACG occurs in both fragments.
    EXPECT_TRUE(std::ranges::all_of(counts, [](auto count) { return count > 0; }));
}

TYPED_TEST(ReferenceIndexTest, MultiIndexKeepsKmersSpanningInternalBinBoundaries)
{
    std::string const reference = "ACGTTGCAAGCTTAGCCGATCGGATCCTAGGCATGCAACGTTAGCATCGATGCCGTA";
    auto const cfg = ibf_config(5, true);
    typename TestFixture::Index index{"ref", this->fragments({reference}), cfg};

    auto const counts = this->hits(index, reference);

    ASSERT_EQ(counts.size(), reference.size() - 4);
    EXPECT_TRUE(std::ranges::all_of(counts, [](auto count) { return count >= 1; }));
}

TYPED_TEST(ReferenceIndexTest, MultiIndexToleratesFragmentsShorterThanKmer)
{
    auto const cfg = ibf_config(4, true);
    typename TestFixture::Index index{"ref", this->fragments({"ACGTAC", "AC", ""}), cfg};

    EXPECT_EQ(index.bin_count(), 3u);
    EXPECT_EQ(index.index_file_paths(this->dir_ / "ref.ibf").size(), 3u);

    auto const counts = this->hits(index, "ACGTAC");
    EXPECT_EQ(counts, (std::vector<std::size_t>{1, 1, 1}));
}

TEST(ReferenceIndexDna5Test, IgnoresWindowsContainingAmbiguousBases)
{
    auto const cfg = ibf_config(4);
    ReferenceIndexDna5 index{"ref", make_sequences<seqan3::dna5_vector>({"AAAACCCCNNNNGGGG"}), cfg};

    auto const counts = index.count_query_kmer_hits(make_sequence<seqan3::dna5_vector>("AAAACNNNCCCC"));

    ASSERT_EQ(counts.size(), 9u);
    EXPECT_EQ(counts[0], 1u);  // AAAA
    EXPECT_EQ(counts[1], 1u);  // AAAC
    for (std::size_t i = 2; i < 8; ++i)
        EXPECT_EQ(counts[i], 0u) << "window " << i << " overlaps an N";
    EXPECT_EQ(counts[8], 1u);  // CCCC
}

TEST(ReferenceIndexDna5Test, MultiIndexIgnoresWindowsContainingAmbiguousBases)
{
    auto const cfg = ibf_config(5, true);
    ReferenceIndexDna5 index{"ref", make_sequences<seqan3::dna5_vector>({"AAAACC", "AACCCC"}), cfg};

    auto const boundary = index.count_query_kmer_hits(make_sequence<seqan3::dna5_vector>("ACCCC"));
    EXPECT_EQ(boundary, (std::vector<std::size_t>{1}));

    auto const ambiguous = index.count_query_kmer_hits(make_sequence<seqan3::dna5_vector>("AAANNCCCC"));
    ASSERT_EQ(ambiguous.size(), 5u);
    EXPECT_TRUE(std::ranges::all_of(ambiguous, [](auto count) { return count == 0; }));
}

#if defined(LNCRNA_MERS_HAS_HIBF)

Config hibf_config(std::size_t kmer_size)
{
    Config cfg;
    cfg.index_method = IndexMethod::hibf;
    cfg.kmer_size = kmer_size;
    cfg.threads = 1;
    return cfg;
}

TYPED_TEST(ReferenceIndexTest, HibfCountsBinsContainingEachKmer)
{
    auto const cfg = hibf_config(4);
    typename TestFixture::Index index{"ref", this->fragments({"ACGTAC", "GGACGT", "TTTTTT"}), cfg};

    EXPECT_EQ(index.bin_count(), 3u);
    EXPECT_EQ(index.index_file_suffix(), ".hibf");

    auto const counts = this->hits(index, "ACGTAC");
    ASSERT_EQ(counts.size(), 3u);
    EXPECT_GE(counts[0], 2u); // ACGT is in the first two bins.
    EXPECT_GE(counts[1], 1u);
    EXPECT_GE(counts[2], 1u);

    EXPECT_TRUE(this->hits(index, "ACG").empty());
}

TYPED_TEST(ReferenceIndexTest, HibfSerialisesToSinglePath)
{
    auto cfg = hibf_config(4);
    cfg.hibf.threads = 1;
    typename TestFixture::Index index{"ref", this->fragments({"ACGTAC", "GGACGT"}), cfg};
    auto const base_path = this->dir_ / "ref.hibf";

    EXPECT_EQ(index.index_file_paths(base_path), (std::vector<fs::path>{base_path}));

    index.store_to(base_path);
    EXPECT_TRUE(fs::exists(base_path));
    EXPECT_GT(fs::file_size(base_path), 0u);

    auto const message = expect_runtime_error([&] { index.store_to(this->dir_ / "missing_dir" / "ref.hibf"); });
    EXPECT_NE(message.find("Failed to open index output file"), std::string::npos);
}

#else

TYPED_TEST(ReferenceIndexTest, HibfRequestFailsWithoutHibfSupport)
{
    Config cfg;
    cfg.index_method = IndexMethod::hibf;
    cfg.kmer_size = 4;

    auto const message =
        expect_runtime_error([&] { (void) typename TestFixture::Index{"ref", this->fragments({"ACGTAC"}), cfg}; });

    EXPECT_NE(message.find("does not include HIBF support"), std::string::npos);
}

#endif

} // namespace
