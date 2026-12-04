#include "query_processor.hpp"
#include "test_support.hpp"

#include <gtest/gtest.h>

#include <filesystem>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace
{

namespace fs = std::filesystem;

using lncrna_test::make_sequences;
using lncrna_test::read_text;
using lncrna_test::TempDir;
using lncrna_test::write_fasta;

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

template <typename sequence_t>
class QueryProcessorTest : public ::testing::Test
{
protected:
    using Index = ReferenceIndex<sequence_t>;
    using Processor = QueryProcessor<sequence_t>;

    void SetUp() override
    {
        cfg_.query_file = dir_ / "queries.fa";
        cfg_.output_dir = dir_.path();
        cfg_.kmer_size = 3;
        cfg_.hit_threshold = 2;
        cfg_.ibf.hash_functions = 2;
        cfg_.ibf.fpr = 0.001;
    }

    Index make_index(std::vector<std::string> const & fragments)
    {
        return Index{"ref", make_sequences<sequence_t>(fragments), cfg_};
    }

    void write_queries(lncrna_test::FastaRecords const & records)
    {
        write_fasta(cfg_.query_file, records);
    }

    void run_per_ibf(Index & index)
    {
        Processor processor{cfg_, index, "ref"};
        ::testing::internal::CaptureStdout();
        processor.run_write_per_ibf(dir_ / "results_ref.tsv");
        progress_ = ::testing::internal::GetCapturedStdout();
    }

    void run_combined(Index & index, std::size_t ref_idx, std::vector<std::vector<RefResult>> & results)
    {
        Processor processor{cfg_, index, "ref"};
        ::testing::internal::CaptureStdout();
        processor.run_fill_results_col(ref_idx, results);
        progress_ = ::testing::internal::GetCapturedStdout();
    }

    TempDir dir_;
    Config cfg_;
    std::string progress_;
};

using Alphabets = ::testing::Types<seqan3::dna5_vector, seqan3::dna4_vector>;
TYPED_TEST_SUITE(QueryProcessorTest, Alphabets);

TYPED_TEST(QueryProcessorTest, PerIbfModeWritesResultUniqueAndHitFiles)
{
    this->write_queries({{"hit", "ACGTAC"}, {"miss", "GGGGGG"}, {"short", "AC"}});
    auto index = this->make_index({"ACGTA", "TTAAC"});

    this->run_per_ibf(index);

    EXPECT_EQ(read_text(this->dir_ / "results_ref.tsv"),
              "query_index\tref_count\tref_ibf_unique_kmer\tref_pass\tref_pct\n"
              "0\t4\t4\t1\t1.0000\n"
              "1\t0\t0\t0\t0.0000\n"
              "2\t0\t0\t0\t0.0000\n");
    EXPECT_EQ(read_text(this->dir_ / "unique_mers" / "ref.tsv"),
              "query_index\tibf_unique_kmer\n"
              "0\tACG\n"
              "0\tCGT\n"
              "0\tGTA\n"
              "0\tTAC\n"
              "1\t\n"
              "2\t\n");
    EXPECT_EQ(read_text(this->dir_ / "ref_kmers.tsv"),
              "query_index\tkmer_indices\tkmer_counts\n"
              "0\t1/2/3/4\t1/1/1/1\n"
              "1\t\t\n"
              "2\t\t\n");
    EXPECT_NE(this->progress_.find("[per-IBF] ref 'ref', query 3"), std::string::npos);
    EXPECT_EQ(this->progress_.back(), '\n');
}

TYPED_TEST(QueryProcessorTest, ReportsPartialMatchesAndMultiBinHits)
{
    this->cfg_.hit_threshold = 3;
    this->write_queries({{"q", "ACGTTTTT"}});
    auto index = this->make_index({"ACGTA", "CACGT"});

    this->run_per_ibf(index);

    // ACG and CGT occur in both bins; GTT, TTT and their reverse complements do not occur.
    EXPECT_EQ(read_text(this->dir_ / "results_ref.tsv"),
              "query_index\tref_count\tref_ibf_unique_kmer\tref_pass\tref_pct\n"
              "0\t4\t0\t1\t0.6667\n");
    EXPECT_EQ(read_text(this->dir_ / "unique_mers" / "ref.tsv"), "query_index\tibf_unique_kmer\n0\t\n");
    EXPECT_EQ(read_text(this->dir_ / "ref_kmers.tsv"),
              "query_index\tkmer_indices\tkmer_counts\n"
              "0\t1/2\t2/2\n");
}

TYPED_TEST(QueryProcessorTest, ListsRepeatedUniqueKmerOnlyOnce)
{
    this->cfg_.hit_threshold = 0;
    this->write_queries({{"q", "ACGACG"}});
    auto index = this->make_index({"ACGAC"});

    this->run_per_ibf(index);

    EXPECT_EQ(read_text(this->dir_ / "unique_mers" / "ref.tsv"),
              "query_index\tibf_unique_kmer\n"
              "0\tACG\n"
              "0\tCGA\n"
              "0\tGAC\n");
    EXPECT_EQ(read_text(this->dir_ / "results_ref.tsv"),
              "query_index\tref_count\tref_ibf_unique_kmer\tref_pass\tref_pct\n"
              "0\t4\t3\t1\t1.0000\n");
}

TYPED_TEST(QueryProcessorTest, CombinedModeFillsRequestedColumn)
{
    this->write_queries({{"hit", "ACGTAC"}, {"miss", "GGGGGG"}});
    auto index = this->make_index({"ACGTA", "TTAAC"});
    std::vector<std::vector<RefResult>> results(2, std::vector<RefResult>(2));

    this->run_combined(index, 1, results);

    EXPECT_EQ(results[0][1].count, 4u);
    EXPECT_EQ(results[0][1].ibf_unique_kmers, 4u);
    EXPECT_TRUE(results[0][1].pass);
    EXPECT_DOUBLE_EQ(results[0][1].pct, 1.0);
    EXPECT_EQ(results[1][1].count, 0u);
    EXPECT_EQ(results[1][1].ibf_unique_kmers, 0u);
    EXPECT_FALSE(results[1][1].pass);
    EXPECT_DOUBLE_EQ(results[1][1].pct, 0.0);

    EXPECT_EQ(results[0][0].count, 0u);
    EXPECT_FALSE(results[0][0].pass);

    EXPECT_EQ(read_text(this->dir_ / "ref_kmers.tsv"),
              "query_index\tkmer_indices\tkmer_counts\n"
              "0\t1/2/3/4\t1/1/1/1\n"
              "1\t\t\n");
    EXPECT_EQ(read_text(this->dir_ / "unique_mers" / "ref.tsv"),
              "query_index\tibf_unique_kmer\n"
              "0\tACG\n"
              "0\tCGT\n"
              "0\tGTA\n"
              "0\tTAC\n"
              "1\t\n");
    EXPECT_FALSE(fs::exists(this->dir_ / "results_ref.tsv"));
    EXPECT_NE(this->progress_.find("[combined] ref 2 'ref', query 2/2"), std::string::npos);
}

TYPED_TEST(QueryProcessorTest, CombinedModeRejectsMoreQueriesThanRows)
{
    this->write_queries({{"a", "ACGTAC"}, {"b", "ACGTAC"}});
    auto index = this->make_index({"ACGTA"});
    std::vector<std::vector<RefResult>> results(1, std::vector<RefResult>(1));

    auto const message = expect_runtime_error([&] { this->run_combined(index, 0, results); });
    (void) ::testing::internal::GetCapturedStdout();

    EXPECT_NE(message.find("More queries in file than allocated rows"), std::string::npos);
}

TYPED_TEST(QueryProcessorTest, CombinedModeRejectsFewerQueriesThanRows)
{
    this->write_queries({{"a", "ACGTAC"}});
    auto index = this->make_index({"ACGTA"});
    std::vector<std::vector<RefResult>> results(3, std::vector<RefResult>(1));

    auto const message = expect_runtime_error([&] { this->run_combined(index, 0, results); });
    (void) ::testing::internal::GetCapturedStdout();

    EXPECT_NE(message.find("Fewer queries in file than rows"), std::string::npos);
}

TYPED_TEST(QueryProcessorTest, CombinedModeRejectsReferenceColumnOutOfRange)
{
    this->write_queries({{"a", "ACGTAC"}});
    auto index = this->make_index({"ACGTA"});
    std::vector<std::vector<RefResult>> results(1, std::vector<RefResult>(1));

    auto const message = expect_runtime_error([&] { this->run_combined(index, 1, results); });
    (void) ::testing::internal::GetCapturedStdout();

    EXPECT_NE(message.find("ref_idx out of range"), std::string::npos);
}

TYPED_TEST(QueryProcessorTest, ReportsUnwritableOutputs)
{
    this->write_queries({{"a", "ACGTAC"}});
    auto index = this->make_index({"ACGTA"});
    std::vector<std::vector<RefResult>> results(1, std::vector<RefResult>(1));
    typename TestFixture::Processor processor{this->cfg_, index, "ref"};

    // A directory at a file location makes the corresponding ofstream fail.
    auto const result_path = this->dir_ / "results_ref.tsv";
    fs::create_directories(result_path);
    EXPECT_NE(expect_runtime_error([&] { processor.run_write_per_ibf(result_path); })
                  .find("Failed to open per-IBF result file"),
              std::string::npos);
    fs::remove(result_path);

    auto const unique_path = this->dir_ / "unique_mers" / "ref.tsv";
    fs::create_directories(unique_path);
    EXPECT_NE(expect_runtime_error([&] { processor.run_write_per_ibf(result_path); })
                  .find("Failed to open IBF unique k-mer output file"),
              std::string::npos);
    EXPECT_NE(expect_runtime_error([&] { processor.run_fill_results_col(0, results); })
                  .find("Failed to open IBF unique k-mer output file"),
              std::string::npos);
    fs::remove(unique_path);

    auto const kmer_hits_path = this->dir_ / "ref_kmers.tsv";
    fs::create_directories(kmer_hits_path);
    EXPECT_NE(expect_runtime_error([&] { processor.run_write_per_ibf(result_path); })
                  .find("Failed to open k-mer hit output file"),
              std::string::npos);
    EXPECT_NE(expect_runtime_error([&] { processor.run_fill_results_col(0, results); })
                  .find("Failed to open k-mer hit output file"),
              std::string::npos);
}

TYPED_TEST(QueryProcessorTest, HibfModeSanitisesQueriesBeforeCounting)
{
    // The processor's own configuration selects query sanitisation; the index stays a flat IBF.
    auto index = this->make_index({"ACGTA"});
    this->cfg_.index_method = IndexMethod::hibf;
    this->cfg_.hit_threshold = 1;
    this->write_queries({{"a", "ACNGTA"}});
    std::vector<std::vector<RefResult>> results(1, std::vector<RefResult>(1));

    this->run_per_ibf(index);
    this->run_combined(index, 0, results);

    if constexpr (std::is_same_v<TypeParam, seqan3::dna4_vector>)
    {
        // N is removed, so the query becomes ACGTA with three matching k-mers.
        EXPECT_EQ(read_text(this->dir_ / "results_ref.tsv"),
                  "query_index\tref_count\tref_ibf_unique_kmer\tref_pass\tref_pct\n"
                  "0\t3\t3\t1\t1.0000\n");
        EXPECT_EQ(results[0][0].count, 3u);
    }
    else
    {
        // N is retained, so only GTA is an unambiguous match among four windows.
        EXPECT_EQ(read_text(this->dir_ / "results_ref.tsv"),
                  "query_index\tref_count\tref_ibf_unique_kmer\tref_pass\tref_pct\n"
                  "0\t1\t1\t1\t0.2500\n");
        EXPECT_EQ(results[0][0].count, 1u);
    }
}

} // namespace
