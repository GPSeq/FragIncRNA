#include "fragmenter.hpp"
#include "test_support.hpp"

#include <gtest/gtest.h>

#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include <zlib.h>

namespace
{

using lncrna_test::read_text;
using lncrna_test::TempDir;
using lncrna_test::to_string;
using lncrna_test::write_fasta;

template <typename sequence_t>
std::vector<std::string> as_strings(std::vector<sequence_t> const & fragments)
{
    std::vector<std::string> out;
    out.reserve(fragments.size());
    for (auto const & fragment : fragments)
        out.push_back(to_string(fragment));
    return out;
}

template <typename sequence_t>
class FragmenterTest : public ::testing::Test
{
protected:
    static constexpr bool is_dna4 = std::is_same_v<sequence_t, seqan3::dna4_vector>;

    std::vector<std::string> fragment(Config const & cfg,
                                      lncrna_test::FastaRecords const & records,
                                      std::string const & ref_id = "ref")
    {
        auto const fasta = dir_ / "reference.fa";
        write_fasta(fasta, records);
        Fragmenter<sequence_t> fragmenter{cfg};
        return as_strings(fragmenter.fragment_reference(fasta, ref_id));
    }

    TempDir dir_;
};

using Alphabets = ::testing::Types<seqan3::dna5_vector, seqan3::dna4_vector>;
TYPED_TEST_SUITE(FragmenterTest, Alphabets);

TYPED_TEST(FragmenterTest, IbfModeOverlapsByKmerSizeMinusOne)
{
    Config cfg;
    cfg.fragment_size = 5;
    cfg.kmer_size = 4;

    auto const fragments = this->fragment(cfg, {{"ref1", "ACGTACGTAA"}});

    std::vector<std::string> const expected{"ACGTA", "GTACG", "ACGTA", "GTAA", "AA"};
    EXPECT_EQ(fragments, expected);
}

TYPED_TEST(FragmenterTest, HibfModeUsesFixedOverlapOfThree)
{
    Config cfg;
    cfg.index_method = IndexMethod::hibf;
    cfg.fragment_size = 6;
    cfg.kmer_size = 5;

    auto const fragments = this->fragment(cfg, {{"ref1", "AAAAAACCCCCC"}});

    std::vector<std::string> const expected{"AAAAAA", "AAACCC", "CCCCCC", "CCC"};
    EXPECT_EQ(fragments, expected);
}

TYPED_TEST(FragmenterTest, ZeroKmerSizeProducesNonOverlappingFragments)
{
    Config cfg;
    cfg.fragment_size = 4;
    cfg.kmer_size = 0;

    auto const fragments = this->fragment(cfg, {{"ref1", "ACGTACGTAC"}});

    std::vector<std::string> const expected{"ACGT", "ACGT", "AC"};
    EXPECT_EQ(fragments, expected);
}

TYPED_TEST(FragmenterTest, KmerLargerThanFragmentClampsOverlapToFragmentMinusOne)
{
    Config cfg;
    cfg.fragment_size = 4;
    cfg.kmer_size = 10;

    auto const fragments = this->fragment(cfg, {{"ref1", "ACGTAC"}});

    std::vector<std::string> const expected{"ACGT", "CGTA", "GTAC", "TAC", "AC", "C"};
    EXPECT_EQ(fragments, expected);
}

TYPED_TEST(FragmenterTest, SequenceShorterThanFragmentYieldsSingleFragment)
{
    Config cfg;
    cfg.fragment_size = 50;
    cfg.kmer_size = 4;

    auto const fragments = this->fragment(cfg, {{"ref1", "ACGTAC"}});

    std::vector<std::string> const expected{"ACGTAC"};
    EXPECT_EQ(fragments, expected);
}

TYPED_TEST(FragmenterTest, FragmentsEveryRecordIndependently)
{
    Config cfg;
    cfg.fragment_size = 4;
    cfg.kmer_size = 2;

    auto const fragments = this->fragment(cfg, {{"chr1", "AAAACCC"}, {"chr2", "GGGGTT"}});

    std::vector<std::string> const expected{"AAAA", "ACCC", "C", "GGGG", "GTT"};
    EXPECT_EQ(fragments, expected);
}

TYPED_TEST(FragmenterTest, HandlesAmbiguousBasesPerAlphabet)
{
    Config cfg;
    cfg.fragment_size = 4;
    cfg.kmer_size = 1;

    auto const fragments = this->fragment(cfg, {{"ref1", "ACNNGT"}});

    if constexpr (TestFixture::is_dna4)
        EXPECT_EQ(fragments, (std::vector<std::string>{"ACGT"}));
    else
        EXPECT_EQ(fragments, (std::vector<std::string>{"ACNN", "GT"}));
}

TYPED_TEST(FragmenterTest, ReadsGzipCompressedFasta)
{
    auto const fasta_gz = this->dir_ / "reference.fa.gz";
    std::string const content = ">ref1\nACGTACGTAA\n";
    gzFile gz = gzopen(fasta_gz.c_str(), "wb");
    ASSERT_NE(gz, nullptr);
    ASSERT_EQ(gzwrite(gz, content.data(), static_cast<unsigned>(content.size())), static_cast<int>(content.size()));
    ASSERT_EQ(gzclose(gz), Z_OK);

    Config cfg;
    cfg.fragment_size = 5;
    cfg.kmer_size = 4;
    Fragmenter<TypeParam> fragmenter{cfg};

    auto const fragments = as_strings(fragmenter.fragment_reference(fasta_gz, "ref1"));

    std::vector<std::string> const expected{"ACGTA", "GTACG", "ACGTA", "GTAA", "AA"};
    EXPECT_EQ(fragments, expected);
}

TYPED_TEST(FragmenterTest, WritesFragmentFastaWithGlobalIdsWhenEnabled)
{
    auto const out_dir = this->dir_ / "nested" / "out";

    Config cfg;
    cfg.fragment_size = 4;
    cfg.kmer_size = 2;
    cfg.store_fragments = true;
    cfg.output_dir = out_dir;

    auto const fragments = this->fragment(cfg, {{"chr1", "AAAACCC"}, {"chr2", "GGGGTT"}}, "genome");

    std::vector<std::string> const expected{"AAAA", "ACCC", "C", "GGGG", "GTT"};
    EXPECT_EQ(fragments, expected);

    auto const fragment_file = out_dir / "genome_fragments.fasta";
    ASSERT_TRUE(std::filesystem::exists(fragment_file));
    EXPECT_EQ(read_text(fragment_file),
              ">genome_frag0\nAAAA\n"
              ">genome_frag1\nACCC\n"
              ">genome_frag2\nC\n"
              ">genome_frag3\nGGGG\n"
              ">genome_frag4\nGTT\n");
}

TYPED_TEST(FragmenterTest, DoesNotWriteFragmentFastaByDefault)
{
    auto const out_dir = this->dir_ / "out";

    Config cfg;
    cfg.fragment_size = 4;
    cfg.kmer_size = 2;
    cfg.output_dir = out_dir;

    (void) this->fragment(cfg, {{"chr1", "AAAACCC"}}, "genome");

    EXPECT_FALSE(std::filesystem::exists(out_dir));
}

TYPED_TEST(FragmenterTest, RejectsFragmentSizeBelowFour)
{
    Config cfg;
    cfg.fragment_size = 3;

    try
    {
        (void) this->fragment(cfg, {{"ref1", "ACGT"}});
        FAIL() << "Expected std::runtime_error";
    }
    catch (std::runtime_error const & ex)
    {
        EXPECT_NE(std::string{ex.what()}.find("fragment_size must be >= 4"), std::string::npos);
    }
}

TYPED_TEST(FragmenterTest, ThrowsWhenReferenceIsMissing)
{
    Config cfg;
    cfg.fragment_size = 10;
    Fragmenter<TypeParam> fragmenter{cfg};

    EXPECT_ANY_THROW((void) fragmenter.fragment_reference(this->dir_ / "missing.fa", "missing"));
}

} // namespace
