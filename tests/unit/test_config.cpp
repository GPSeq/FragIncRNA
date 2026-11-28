#include "config.hpp"
#include "test_support.hpp"

#include <gtest/gtest.h>

#include <stdexcept>
#include <string>

namespace
{

using lncrna_test::TempDir;
using lncrna_test::write_text;

std::string const required_keys = "ref_dir = \"/refs\"\n"
                                  "query_file = \"/queries.fa\"\n"
                                  "fragment_size = 100\n";

std::string const hibf_required_keys = required_keys + "index_method = \"hibf\"\n";

class ConfigLoaderTest : public ::testing::Test
{
protected:
    Config load(std::string const & text)
    {
        auto const path = dir_ / "config.toml";
        write_text(path, text);
        return load_config_from_toml(path);
    }

    std::string load_error(std::string const & text)
    {
        try
        {
            (void) load(text);
        }
        catch (std::runtime_error const & ex)
        {
            return ex.what();
        }
        ADD_FAILURE() << "Expected std::runtime_error for config:\n" << text;
        return {};
    }

    TempDir dir_;
};

TEST_F(ConfigLoaderTest, AppliesDefaultsForOptionalKeys)
{
    auto const cfg = load(required_keys);

    EXPECT_EQ(cfg.ref_dir, "/refs");
    EXPECT_EQ(cfg.query_file, "/queries.fa");
    EXPECT_EQ(cfg.fragment_size, 100u);
    EXPECT_EQ(cfg.output_dir, ".");
    EXPECT_EQ(cfg.output_file, "lncrna_mers_results.tsv");
    EXPECT_EQ(cfg.log_file, "lncrna_mers.log");
    EXPECT_EQ(cfg.index_method, IndexMethod::ibf);
    EXPECT_EQ(cfg.kmer_size, 14u);
    EXPECT_EQ(cfg.hit_threshold, 0u);
    EXPECT_FALSE(cfg.store_fragments);
    EXPECT_FALSE(cfg.store_index);
    EXPECT_FALSE(cfg.cleanup_index);
    EXPECT_TRUE(cfg.single_results_writer);
    EXPECT_EQ(cfg.threads, 0u);
    EXPECT_EQ(cfg.ibf.hash_functions, 3u);
    EXPECT_DOUBLE_EQ(cfg.ibf.fpr, 0.01);
    EXPECT_FALSE(cfg.ibf.multi_indexing);
}

TEST_F(ConfigLoaderTest, ReadsSectionedToml)
{
    auto const cfg = load("[general]\n"
                          "index_method = \"hibf\"\n"
                          "ref_dir = \"/refs\"\n"
                          "query_file = \"/queries.fa\"\n"
                          "fragment_size = 8000\n"
                          "kmer_size = 15\n"
                          "hit_threshold = 13\n"
                          "threads = 8\n"
                          "output_dir = \"./out\"\n"
                          "output_file = \"results.tsv\"\n"
                          "log_file = \"run.log\"\n"
                          "store_fragments = true\n"
                          "store_index = true\n"
                          "cleanup_index = true\n"
                          "single_results_writer = false\n"
                          "\n"
                          "[ibf]\n"
                          "hash_functions = 4\n"
                          "fpr = 0.02\n"
                          "multi_indexing = true\n"
                          "\n"
                          "[hibf]\n"
                          "hash_functions = 3\n"
                          "maximum_fpr = 0.05\n"
                          "relaxed_fpr = 0.30\n"
                          "threads = 4\n"
                          "sketch_bits = 14\n"
                          "tmax = 128\n"
                          "empty_bin_fraction = 0.1\n"
                          "alpha = 1.5\n"
                          "max_rearrangement_ratio = 0.25\n"
                          "disable_estimate_union = true\n"
                          "disable_rearrangement = true\n");

    EXPECT_EQ(cfg.index_method, IndexMethod::hibf);
    EXPECT_EQ(cfg.ref_dir, "/refs");
    EXPECT_EQ(cfg.query_file, "/queries.fa");
    EXPECT_EQ(cfg.fragment_size, 8000u);
    EXPECT_EQ(cfg.kmer_size, 15u);
    EXPECT_EQ(cfg.hit_threshold, 13u);
    EXPECT_EQ(cfg.threads, 8u);
    EXPECT_EQ(cfg.output_dir, "./out");
    EXPECT_EQ(cfg.output_file, "results.tsv");
    EXPECT_EQ(cfg.log_file, "run.log");
    EXPECT_TRUE(cfg.store_fragments);
    EXPECT_TRUE(cfg.store_index);
    EXPECT_TRUE(cfg.cleanup_index);
    EXPECT_FALSE(cfg.single_results_writer);
    EXPECT_EQ(cfg.ibf.hash_functions, 4u);
    EXPECT_DOUBLE_EQ(cfg.ibf.fpr, 0.02);
    EXPECT_TRUE(cfg.ibf.multi_indexing);
    EXPECT_EQ(cfg.hibf.hash_functions, 3u);
    EXPECT_DOUBLE_EQ(cfg.hibf.maximum_fpr, 0.05);
    EXPECT_DOUBLE_EQ(cfg.hibf.relaxed_fpr, 0.30);
    EXPECT_EQ(cfg.hibf.threads, 4u);
    EXPECT_EQ(cfg.hibf.sketch_bits, 14u);
    EXPECT_EQ(cfg.hibf.tmax, 128u);
    EXPECT_DOUBLE_EQ(cfg.hibf.empty_bin_fraction, 0.1);
    EXPECT_DOUBLE_EQ(cfg.hibf.alpha, 1.5);
    EXPECT_DOUBLE_EQ(cfg.hibf.max_rearrangement_ratio, 0.25);
    EXPECT_TRUE(cfg.hibf.disable_estimate_union);
    EXPECT_TRUE(cfg.hibf.disable_rearrangement);
}

TEST_F(ConfigLoaderTest, ReadsUnsectionedKeys)
{
    auto const cfg = load(required_keys +
                          "output_dir = \"out\"\n"
                          "output_file = \"r.tsv\"\n"
                          "log_file = \"r.log\"\n"
                          "index_method = \"ibf\"\n"
                          "kmer_size = 20\n"
                          "hit_threshold = 7\n"
                          "store_fragments = false\n"
                          "store_index = true\n"
                          "cleanup_index = false\n"
                          "single_results_writer = true\n"
                          "threads = 2\n");

    EXPECT_EQ(cfg.output_dir, "out");
    EXPECT_EQ(cfg.output_file, "r.tsv");
    EXPECT_EQ(cfg.log_file, "r.log");
    EXPECT_EQ(cfg.index_method, IndexMethod::ibf);
    EXPECT_EQ(cfg.kmer_size, 20u);
    EXPECT_EQ(cfg.hit_threshold, 7u);
    EXPECT_FALSE(cfg.store_fragments);
    EXPECT_TRUE(cfg.store_index);
    EXPECT_FALSE(cfg.cleanup_index);
    EXPECT_TRUE(cfg.single_results_writer);
    EXPECT_EQ(cfg.threads, 2u);
}

TEST_F(ConfigLoaderTest, IgnoresCommentsBlankLinesAndSurroundingWhitespace)
{
    auto const cfg = load("# leading comment\n"
                          "\n"
                          "   \t\n"
                          "  [ general ]  # section comment\n"
                          "\tref_dir = \"/refs\"   # trailing comment\r\n"
                          "query_file=\"/queries.fa\"\n"
                          "fragment_size = 100\n");

    EXPECT_EQ(cfg.ref_dir, "/refs");
    EXPECT_EQ(cfg.query_file, "/queries.fa");
    EXPECT_EQ(cfg.fragment_size, 100u);
}

TEST_F(ConfigLoaderTest, KeepsHashCharactersInsideQuotedStrings)
{
    auto const cfg = load(required_keys +
                          "output_dir = \"run#1\" # comment\n"
                          "output_file = \"a\\\"#b.tsv\"\n");

    EXPECT_EQ(cfg.output_dir, "run#1");
    EXPECT_EQ(cfg.output_file, "a\"#b.tsv");
}

TEST_F(ConfigLoaderTest, DecodesSupportedEscapeSequences)
{
    auto const cfg = load(required_keys + "log_file = \"a\\\\b\\tc\\nd\\\"e\"\n");

    EXPECT_EQ(cfg.log_file, "a\\b\tc\nd\"e");
}

TEST_F(ConfigLoaderTest, AcceptsBoundaryValues)
{
    auto const cfg = load("ref_dir = \"/r\"\n"
                          "query_file = \"/q\"\n"
                          "fragment_size = 4\n"
                          "kmer_size = 32\n"
                          "[ibf]\n"
                          "hash_functions = 32\n"
                          "fpr = 0.5\n");

    EXPECT_EQ(cfg.fragment_size, 4u);
    EXPECT_EQ(cfg.kmer_size, 32u);
    EXPECT_EQ(cfg.ibf.hash_functions, 32u);
    EXPECT_DOUBLE_EQ(cfg.ibf.fpr, 0.5);
}

TEST_F(ConfigLoaderTest, SkipsIbfValidationInHibfMode)
{
    auto const cfg = load(hibf_required_keys + "[ibf]\nhash_functions = 0\nfpr = 0.9\n");

    EXPECT_EQ(cfg.index_method, IndexMethod::hibf);
    EXPECT_EQ(cfg.ibf.hash_functions, 0u);
}

TEST_F(ConfigLoaderTest, SkipsHibfValidationInIbfMode)
{
    auto const cfg = load(required_keys + "[hibf]\nhash_functions = 0\nsketch_bits = 1\n");

    EXPECT_EQ(cfg.index_method, IndexMethod::ibf);
    EXPECT_EQ(cfg.hibf.sketch_bits, 1u);
}

TEST_F(ConfigLoaderTest, ReportsMissingFile)
{
    auto const missing = dir_ / "does_not_exist.toml";

    try
    {
        (void) load_config_from_toml(missing);
        FAIL() << "Expected std::runtime_error";
    }
    catch (std::runtime_error const & ex)
    {
        EXPECT_NE(std::string{ex.what()}.find("Failed to open config file: " + missing.string()),
                  std::string::npos);
    }
}

TEST_F(ConfigLoaderTest, ReportsLineNumberOfMalformedLine)
{
    auto const message = load_error(required_keys + "\nnot a key value pair\n");

    EXPECT_NE(message.find("Expected key = value"), std::string::npos);
    EXPECT_NE(message.find(":5"), std::string::npos);
}

struct ConfigErrorCase
{
    std::string name;
    std::string text;
    std::string expected_message;
};

class ConfigLoaderErrorTest : public ConfigLoaderTest,
                              public ::testing::WithParamInterface<ConfigErrorCase>
{};

TEST_P(ConfigLoaderErrorTest, RejectsInvalidConfiguration)
{
    auto const & param = GetParam();
    auto const message = load_error(param.text);

    EXPECT_NE(message.find(param.expected_message), std::string::npos)
        << "Actual message: " << message;
}

INSTANTIATE_TEST_SUITE_P(
    Syntax,
    ConfigLoaderErrorTest,
    ::testing::Values(
        ConfigErrorCase{"UnterminatedSection", "[general\n", "Malformed TOML section header"},
        ConfigErrorCase{"UnsupportedSection", "[other]\n", "Unsupported TOML section [other]"},
        ConfigErrorCase{"MissingEquals", "ref_dir \"/refs\"\n", "Expected key = value"},
        ConfigErrorCase{"EmptyKey", " = \"/refs\"\n", "Invalid key/value pair"},
        ConfigErrorCase{"EmptyValue", "ref_dir = \n", "Invalid key/value pair"},
        ConfigErrorCase{"DuplicateKey", required_keys + "fragment_size = 200\n",
                        "Duplicate config key 'fragment_size'"},
        ConfigErrorCase{"DuplicateSectionedKey", "[ibf]\nfpr = 0.1\nfpr = 0.2\n",
                        "Duplicate config key 'ibf.fpr'"},
        ConfigErrorCase{"UnknownKey", required_keys + "unknown = 1\n", "Unknown config key 'unknown'"},
        ConfigErrorCase{"UnknownSectionedKey", "[ibf]\nthreads = 1\n", "Unknown config key 'ibf.threads'"},
        ConfigErrorCase{"UnquotedString", "ref_dir = /refs\n", "must be a TOML string"},
        ConfigErrorCase{"SingleQuoteCharacter", "ref_dir = \"\n", "must be a TOML string"},
        ConfigErrorCase{"MissingClosingQuote", "ref_dir = \"/refs\n", "must be a TOML string"},
        ConfigErrorCase{"UnsupportedEscape", "ref_dir = \"a\\xb\"\n", "Unsupported escape sequence"},
        ConfigErrorCase{"InvalidBool", required_keys + "store_index = yes\n", "must be true or false"},
        ConfigErrorCase{"NonNumericSize", "fragment_size = abc\n",
                        "'fragment_size' must be a non-negative integer"},
        ConfigErrorCase{"TrailingCharsSize", "kmer_size = 12abc\n",
                        "'kmer_size' must be a non-negative integer"},
        ConfigErrorCase{"OutOfRangeSize", "threads = 99999999999999999999999\n",
                        "'threads' must be a non-negative integer"},
        ConfigErrorCase{"NonNumericU64", "hit_threshold = many\n",
                        "'hit_threshold' must be a non-negative integer"},
        ConfigErrorCase{"TrailingCharsU64", "hit_threshold = 3.5\n",
                        "'hit_threshold' must be a non-negative integer"},
        ConfigErrorCase{"NonNumericDouble", "[ibf]\nfpr = low\n", "'ibf.fpr' must be a floating-point number"},
        ConfigErrorCase{"TrailingCharsDouble", "[ibf]\nfpr = 0.1x\n",
                        "'ibf.fpr' must be a floating-point number"},
        ConfigErrorCase{"UnknownIndexMethod", "index_method = \"bloom\"\n",
                        "must be \"ibf\" or \"hibf\""}),
    [](auto const & info) { return info.param.name; });

INSTANTIATE_TEST_SUITE_P(
    Validation,
    ConfigLoaderErrorTest,
    ::testing::Values(
        ConfigErrorCase{"MissingRefDir", "query_file = \"/q\"\nfragment_size = 100\n",
                        "Missing required config key 'ref_dir'"},
        ConfigErrorCase{"MissingQueryFile", "ref_dir = \"/r\"\nfragment_size = 100\n",
                        "Missing required config key 'query_file'"},
        ConfigErrorCase{"FragmentSizeTooSmall", "ref_dir = \"/r\"\nquery_file = \"/q\"\nfragment_size = 3\n",
                        "'fragment_size' must be at least 4"},
        ConfigErrorCase{"KmerSizeZero", required_keys + "kmer_size = 0\n", "'kmer_size' must be in the range [1, 32]"},
        ConfigErrorCase{"KmerSizeTooLarge", required_keys + "kmer_size = 33\n",
                        "'kmer_size' must be in the range [1, 32]"},
        ConfigErrorCase{"IbfHashFunctionsZero", required_keys + "[ibf]\nhash_functions = 0\n",
                        "'ibf.hash_functions' must be in the range [1, 32]"},
        ConfigErrorCase{"IbfHashFunctionsTooLarge", required_keys + "[ibf]\nhash_functions = 33\n",
                        "'ibf.hash_functions' must be in the range [1, 32]"},
        ConfigErrorCase{"IbfFprZero", required_keys + "[ibf]\nfpr = 0.0\n", "'ibf.fpr' must be in the range (0, 0.5]"},
        ConfigErrorCase{"IbfFprTooLarge", required_keys + "[ibf]\nfpr = 0.51\n",
                        "'ibf.fpr' must be in the range (0, 0.5]"},
        ConfigErrorCase{"HibfHashFunctionsZero", hibf_required_keys + "[hibf]\nhash_functions = 0\n",
                        "'hibf.hash_functions' must be in the range [1, 5]"},
        ConfigErrorCase{"HibfHashFunctionsTooLarge", hibf_required_keys + "[hibf]\nhash_functions = 6\n",
                        "'hibf.hash_functions' must be in the range [1, 5]"},
        ConfigErrorCase{"HibfMaximumFprZero", hibf_required_keys + "[hibf]\nmaximum_fpr = 0\n",
                        "'hibf.maximum_fpr' must be in the range (0, 1)"},
        ConfigErrorCase{"HibfMaximumFprOne", hibf_required_keys + "[hibf]\nmaximum_fpr = 1\n",
                        "'hibf.maximum_fpr' must be in the range (0, 1)"},
        ConfigErrorCase{"HibfRelaxedFprZero", hibf_required_keys + "[hibf]\nrelaxed_fpr = 0\n",
                        "'hibf.relaxed_fpr' must be in the range (0, 1)"},
        ConfigErrorCase{"HibfRelaxedFprOne", hibf_required_keys + "[hibf]\nrelaxed_fpr = 1\n",
                        "'hibf.relaxed_fpr' must be in the range (0, 1)"},
        ConfigErrorCase{"HibfRelaxedBelowMaximum",
                        hibf_required_keys + "[hibf]\nmaximum_fpr = 0.2\nrelaxed_fpr = 0.1\n",
                        "'hibf.relaxed_fpr' must be >= 'hibf.maximum_fpr'"},
        ConfigErrorCase{"HibfSketchBitsTooSmall", hibf_required_keys + "[hibf]\nsketch_bits = 4\n",
                        "'hibf.sketch_bits' must be in the range [5, 32]"},
        ConfigErrorCase{"HibfSketchBitsTooLarge", hibf_required_keys + "[hibf]\nsketch_bits = 33\n",
                        "'hibf.sketch_bits' must be in the range [5, 32]"},
        ConfigErrorCase{"HibfEmptyBinFractionNegative", hibf_required_keys + "[hibf]\nempty_bin_fraction = -0.1\n",
                        "'hibf.empty_bin_fraction' must be in the range [0.0, 1.0)"},
        ConfigErrorCase{"HibfEmptyBinFractionOne", hibf_required_keys + "[hibf]\nempty_bin_fraction = 1.0\n",
                        "'hibf.empty_bin_fraction' must be in the range [0.0, 1.0)"},
        ConfigErrorCase{"HibfAlphaZero", hibf_required_keys + "[hibf]\nalpha = 0\n", "'hibf.alpha' must be positive"},
        ConfigErrorCase{"HibfRearrangementNegative", hibf_required_keys + "[hibf]\nmax_rearrangement_ratio = -0.1\n",
                        "'hibf.max_rearrangement_ratio' must be in the range [0.0, 1.0]"},
        ConfigErrorCase{"HibfRearrangementTooLarge", hibf_required_keys + "[hibf]\nmax_rearrangement_ratio = 1.1\n",
                        "'hibf.max_rearrangement_ratio' must be in the range [0.0, 1.0]"}),
    [](auto const & info) { return info.param.name; });

} // namespace
