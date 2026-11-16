/**
 * @file reference_index.cpp
 * @brief Implementation of the legacy reference index.
 */

#include "reference_index.hpp"

#include "logger.hpp"
#include "kmer_windows.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>

#include <cereal/archives/binary.hpp>

#include <seqan3/search/views/kmer_hash.hpp>
#if defined(LNCRNA_MERS_HAS_HIBF)
#include <hibf/config.hpp>
#include <hibf/hierarchical_interleaved_bloom_filter.hpp>
#endif

namespace
{

/*
* @fn compute_flat_bin_bits
* @brief Computes the number of bits per IBF bin from fragment length and false-positive settings.
* @signature std::size_t compute_flat_bin_bits(std::vector<sequence_t> const & fragments, Config const & cfg, std::string const & ref_name);
* @param fragments: reference fragments used to estimate maximum k-mer count per bin.
* @param cfg: application configuration containing k-mer and IBF settings.
* @param ref_name: reference name used in error messages.
* @throws std::runtime_error when k-mer settings are incompatible with the fragments.
* @return Number of bits to allocate per IBF bin.
*/
template <typename sequence_t>
std::size_t compute_flat_bin_bits(std::vector<sequence_t> const & fragments, Config const & cfg, std::string const & ref_name)
{
    std::size_t max_len = 0;
    for (auto const & f : fragments)
        max_len = std::max<std::size_t>(max_len, f.size());

    if (cfg.kmer_size == 0 || cfg.kmer_size > max_len)
        throw std::runtime_error{
            "kmer_size must be > 0 and <= maximum fragment length for reference '" + ref_name + "'."};

    double n = static_cast<double>(max_len >= cfg.kmer_size ? max_len - cfg.kmer_size + 1 : 1);
    double k = static_cast<double>(cfg.ibf.hash_functions);
    double p = cfg.ibf.fpr;

    double p_root = std::pow(p, 1.0 / k);
    double denom = std::log(1.0 - p_root);
    if (!std::isfinite(denom) || denom == 0.0)
        denom = -1.0;

    auto const bits = static_cast<std::size_t>(std::ceil(-k * n / denom));
    return std::max<std::size_t>(bits, 1024u);
}

/*
* @fn count_hits_with_flat_ibf
* @brief Counts flat IBF bin matches for every k-mer in a query sequence.
* @signature std::vector<std::size_t> count_hits_with_flat_ibf(seqan3::interleaved_bloom_filter<> const & ibf, seqan3::dna5_vector const & seq, std::size_t const kmer_size);
* @param ibf: flat interleaved Bloom filter to query.
* @param seq: query DNA sequence.
* @param kmer_size: k-mer length used to hash the query sequence.
* @throws None.
* @return Per-k-mer bin hit counts.
*/
std::vector<std::size_t> count_hits_with_flat_ibf(seqan3::interleaved_bloom_filter<> const & ibf,
                                                  auto const & seq,
                                                  std::size_t const kmer_size)
{
    if (seq.size() < kmer_size) return {};
    std::vector<std::size_t> counts(seq.size() - kmer_size + 1, 0);
    auto agent = ibf.membership_agent();
    fraglncrna::RollingDnaWindow maker{kmer_size};
    for (std::size_t pos = 0; pos < seq.size(); ++pos)
    {
        auto window = maker.push(seqan3::to_char(seq[pos]));
        if (!window || !window->valid) continue;
        auto const & matches = agent.bulk_contains(window->canonical());
        counts[pos + 1 - kmer_size] = std::ranges::count(matches, 1);
    }

    return counts;
}

std::vector<std::size_t> count_hits_with_flat_ibfs(
    std::vector<std::unique_ptr<seqan3::interleaved_bloom_filter<>>> const & ibfs,
    auto const & seq,
    std::size_t const kmer_size)
{
    std::vector<std::size_t> total_counts;

    for (auto const & ibf : ibfs)
    {
        auto counts = count_hits_with_flat_ibf(*ibf, seq, kmer_size);
        if (total_counts.empty())
        {
            total_counts = std::move(counts);
            continue;
        }

        if (counts.size() != total_counts.size())
            throw std::runtime_error{"Internal error: inconsistent multi-IBF query count lengths."};

        for (std::size_t i = 0; i < total_counts.size(); ++i)
            total_counts[i] += counts[i];
    }

    return total_counts;
}

template <typename sequence_t>
std::vector<sequence_t> split_fragment_for_multi_ibf(sequence_t const & fragment, Config const & cfg)
{
    std::vector<sequence_t> bins;
    if (fragment.empty())
        return bins;

    std::size_t const kmer_size = std::max<std::size_t>(cfg.kmer_size, 1u);
    std::size_t const estimated_kmers =
        fragment.size() >= kmer_size ? fragment.size() - kmer_size + 1 : 1u;
    std::size_t const desired_bins =
        std::max<std::size_t>(1u, static_cast<std::size_t>(std::ceil(std::sqrt(estimated_kmers))));
    std::size_t const target_len =
        std::max<std::size_t>(kmer_size, (fragment.size() + desired_bins - 1) / desired_bins);
    std::size_t const overlap = kmer_size > 0 ? kmer_size - 1 : 0;
    std::size_t const step = target_len > overlap ? target_len - overlap : 1u;

    for (std::size_t pos = 0; pos < fragment.size();)
    {
        std::size_t const remaining = fragment.size() - pos;
        std::size_t const len = std::min<std::size_t>(target_len, remaining);

        sequence_t bin;
        bin.resize(len);
        std::copy_n(fragment.begin() + static_cast<std::ptrdiff_t>(pos),
                    static_cast<std::ptrdiff_t>(len),
                    bin.begin());
        bins.push_back(std::move(bin));

        if (remaining <= step)
            break;
        pos += step;
    }

    return bins;
}

#if defined(LNCRNA_MERS_HAS_HIBF)
/*
* @fn count_hits_with_hibf
* @brief Counts HIBF bin matches for every k-mer in a query sequence.
* @signature std::vector<std::size_t> count_hits_with_hibf(seqan::hibf::hierarchical_interleaved_bloom_filter const & hibf, seqan3::dna5_vector const & seq, std::size_t const kmer_size);
* @param hibf: hierarchical interleaved Bloom filter to query.
* @param seq: query DNA sequence.
* @param kmer_size: k-mer length used to hash the query sequence.
* @throws None.
* @return Per-k-mer bin hit counts.
*/
std::vector<std::size_t> count_hits_with_hibf(seqan::hibf::hierarchical_interleaved_bloom_filter const & hibf,
                                              auto const & seq,
                                              std::size_t const kmer_size)
{
    std::vector<std::size_t> counts;

    if (seq.size() < kmer_size)
        return counts;

    counts.reserve(seq.size() - kmer_size + 1);

    auto agent = hibf.membership_agent();
    auto hash_view = seq | seqan3::views::kmer_hash(seqan3::ungapped{static_cast<uint8_t>(kmer_size)});

    for (auto const hash : hash_view)
    {
        std::array<uint64_t, 1> const single_hash{static_cast<uint64_t>(hash)};
        auto const & matches = agent.membership_for(single_hash, 1u);
        counts.push_back(matches.size());
    }

    return counts;
}
#endif

} // namespace

/*
* @fn ReferenceIndex
* @brief Builds an IBF or HIBF index for the fragments of one reference.
* @signature ReferenceIndex::ReferenceIndex(std::string ref_name, std::vector<seqan3::dna5_vector> const & fragments, Config const & cfg);
* @param ref_name: reference name associated with the index.
* @param fragments: DNA fragments to insert into the index.
* @param cfg: application configuration controlling index type and parameters.
* @throws std::runtime_error when fragments are empty, k-mer settings are invalid, or HIBF support is unavailable.
* @return None.
*/
template <typename sequence_t>
ReferenceIndex<sequence_t>::ReferenceIndex(std::string ref_name,
                                           std::vector<sequence_t> const & fragments,
                                           Config const & cfg)
    : ref_name_{std::move(ref_name)}
    , cfg_{cfg}
    , user_bin_count_{fragments.size()}
{
    if (fragments.empty())
        throw std::runtime_error{"No fragments supplied for reference '" + ref_name_ + "'."};

    if (cfg_.index_method == IndexMethod::ibf)
    {
        if (cfg_.ibf.multi_indexing)
            build_multi_ibf(fragments);
        else
            build_ibf(fragments);
    }
#if defined(LNCRNA_MERS_HAS_HIBF)
    else
    {
        build_hibf(fragments);
    }
#else
    else
    {
        throw std::runtime_error("This build does not include HIBF support. Reconfigure with a GCC >= 12 toolchain.");
    }
#endif
}

/*
* @fn ~ReferenceIndex
* @brief Destroys the reference index and releases owned index storage.
* @signature ReferenceIndex::~ReferenceIndex();
* @param None.
* @throws None.
* @return None.
*/
template <typename sequence_t>
ReferenceIndex<sequence_t>::~ReferenceIndex() = default;

/*
* @fn bin_count
* @brief Returns the number of user bins represented by the reference fragments.
* @signature std::size_t ReferenceIndex::bin_count() const noexcept;
* @param None.
* @throws None.
* @return Number of user bins.
*/
template <typename sequence_t>
std::size_t ReferenceIndex<sequence_t>::bin_count() const noexcept
{
    return user_bin_count_;
}

/*
* @fn count_query_kmer_hits
* @brief Counts how many index bins match each k-mer in a query sequence.
* @signature std::vector<std::size_t> ReferenceIndex::count_query_kmer_hits(seqan3::dna5_vector const & seq) const;
* @param seq: query DNA sequence to search against the index.
* @throws std::runtime_error when HIBF search is requested in a build without HIBF support.
* @return Per-k-mer hit counts.
*/
template <typename sequence_t>
std::vector<std::size_t> ReferenceIndex<sequence_t>::count_query_kmer_hits(sequence_t const & seq) const
{
    if (cfg_.index_method == IndexMethod::ibf)
    {
        if (cfg_.ibf.multi_indexing)
            return count_hits_with_flat_ibfs(ibfs_, seq, cfg_.kmer_size);
        return count_hits_with_flat_ibf(*ibf_, seq, cfg_.kmer_size);
    }

#if defined(LNCRNA_MERS_HAS_HIBF)
    return count_hits_with_hibf(*hibf_, seq, cfg_.kmer_size);
#else
    throw std::runtime_error("This build does not include HIBF support.");
#endif
}

/*
* @fn index_file_suffix
* @brief Returns the file suffix used when serializing the selected index type.
* @signature std::string ReferenceIndex::index_file_suffix() const;
* @param None.
* @throws None.
* @return Index file suffix.
*/
template <typename sequence_t>
std::string ReferenceIndex<sequence_t>::index_file_suffix() const
{
    return cfg_.index_method == IndexMethod::ibf ? ".ibf" : ".hibf";
}

template <typename sequence_t>
std::vector<std::filesystem::path>
ReferenceIndex<sequence_t>::index_file_paths(std::filesystem::path const & base_path) const
{
    if (cfg_.index_method != IndexMethod::ibf || !cfg_.ibf.multi_indexing)
        return {base_path};

    std::vector<std::filesystem::path> paths;
    paths.reserve(ibfs_.size());

    auto const parent = base_path.parent_path();
    auto const stem = base_path.stem().string();
    auto const suffix = index_file_suffix();

    for (std::size_t i = 0; i < ibfs_.size(); ++i)
        paths.push_back(parent / (stem + "_multi_" + std::to_string(i) + suffix));

    return paths;
}

/*
* @fn store_to
* @brief Serializes the selected index to a binary archive file.
* @signature void ReferenceIndex::store_to(std::filesystem::path const & out_path) const;
* @param out_path: path to the binary index output file.
* @throws std::runtime_error when the file cannot be opened or HIBF support is unavailable.
* @return None.
*/
template <typename sequence_t>
void ReferenceIndex<sequence_t>::store_to(std::filesystem::path const & out_path) const
{
    if (cfg_.index_method == IndexMethod::ibf)
    {
        if (cfg_.ibf.multi_indexing)
        {
            auto const paths = index_file_paths(out_path);
            for (std::size_t i = 0; i < ibfs_.size(); ++i)
            {
                std::ofstream os(paths[i], std::ios::binary);
                if (!os)
                    throw std::runtime_error{"Failed to open index output file: " + paths[i].string()};

                cereal::BinaryOutputArchive archive(os);
                archive(*ibfs_[i]);
            }
            return;
        }

        std::ofstream os(out_path, std::ios::binary);
        if (!os)
            throw std::runtime_error{"Failed to open index output file: " + out_path.string()};

        cereal::BinaryOutputArchive archive(os);
        archive(*ibf_);
    }
#if defined(LNCRNA_MERS_HAS_HIBF)
    else
    {
        std::ofstream os(out_path, std::ios::binary);
        if (!os)
            throw std::runtime_error{"Failed to open index output file: " + out_path.string()};

        cereal::BinaryOutputArchive archive(os);
        archive(*hibf_);
    }
#else
    else
        throw std::runtime_error("This build does not include HIBF support.");
#endif
}

template <typename sequence_t>
void ReferenceIndex<sequence_t>::build_multi_ibf(std::vector<sequence_t> const & fragments)
{
    using seqan3::bin_count;
    using seqan3::bin_index;
    using seqan3::bin_size;
    using seqan3::hash_function_count;

    std::size_t max_len = 0;
    for (auto const & f : fragments)
        max_len = std::max<std::size_t>(max_len, f.size());

    if (cfg_.kmer_size == 0 || cfg_.kmer_size > max_len)
        throw std::runtime_error{
            "kmer_size must be > 0 and <= maximum fragment length for reference '" + ref_name_ + "'."};

    ibfs_.reserve(fragments.size());

    std::size_t total_bins = 0;
    for (auto const & fragment : fragments)
    {
        auto bins = split_fragment_for_multi_ibf(fragment, cfg_);
        if (bins.empty())
            bins.push_back(fragment);

        std::size_t max_bin_len = 0;
        for (auto const & bin : bins)
            max_bin_len = std::max<std::size_t>(max_bin_len, bin.size());

        auto const bin_bits = max_bin_len < cfg_.kmer_size ? 1024u : compute_flat_bin_bits(bins, cfg_, ref_name_);
        auto ibf = std::make_unique<seqan3::interleaved_bloom_filter<>>(
            bin_count{bins.size()},
            bin_size{bin_bits},
            hash_function_count{cfg_.ibf.hash_functions}
        );

        std::size_t bin_idx = 0;
        for (auto const & bin : bins)
        {
            fraglncrna::RollingDnaWindow maker{cfg_.kmer_size};
            for (auto const base : bin)
                if (auto window = maker.push(seqan3::to_char(base)); window && window->valid)
                    ibf->emplace(window->canonical(), bin_index{bin_idx});
            ++bin_idx;
        }

        total_bins += bins.size();
        ibfs_.push_back(std::move(ibf));
    }

    Logger::print_stdout("Built multi-IBF for reference '" + ref_name_ + "'", true);
    Logger::info("Built multi-IBF for reference '" + ref_name_ + "' (" +
                 std::to_string(ibfs_.size()) + " IBFs from " +
                 std::to_string(fragments.size()) + " fragments, " +
                 std::to_string(total_bins) + " total bins, " +
                 std::to_string(cfg_.ibf.hash_functions) + " hash functions, " +
                 "target FPR=" + std::to_string(cfg_.ibf.fpr) + ").");
}

/*
* @fn build_ibf
* @brief Builds a flat interleaved Bloom filter from the reference fragments.
* @signature void ReferenceIndex::build_ibf(std::vector<seqan3::dna5_vector> const & fragments);
* @param fragments: DNA fragments to insert into the IBF.
* @throws std::runtime_error when k-mer settings are invalid.
* @return None.
*/
template <typename sequence_t>
void ReferenceIndex<sequence_t>::build_ibf(std::vector<sequence_t> const & fragments)
{
    using seqan3::bin_count;
    using seqan3::bin_index;
    using seqan3::bin_size;
    using seqan3::hash_function_count;

    std::size_t max_len = 0;
    for (auto const & f : fragments)
        max_len = std::max<std::size_t>(max_len, f.size());

    if (cfg_.kmer_size == 0 || cfg_.kmer_size > max_len)
        throw std::runtime_error{
            "kmer_size must be > 0 and <= maximum fragment length for reference '" + ref_name_ + "'."};

    auto const bin_bits = compute_flat_bin_bits(fragments, cfg_, ref_name_);

    ibf_ = std::make_unique<seqan3::interleaved_bloom_filter<>>(
        bin_count{fragments.size()},
        bin_size{bin_bits},
        hash_function_count{cfg_.ibf.hash_functions}
    );

    std::size_t bin_idx = 0;
    for (auto const & fragment : fragments)
    {
        fraglncrna::RollingDnaWindow maker{cfg_.kmer_size};
        for (auto const base : fragment)
            if (auto window = maker.push(seqan3::to_char(base)); window && window->valid)
                ibf_->emplace(window->canonical(), bin_index{bin_idx});
        ++bin_idx;
    }

    Logger::print_stdout("Built IBF for reference '" + ref_name_ + "'", true);
    Logger::info("Built IBF for reference '" + ref_name_ + "' (" +
                 std::to_string(fragments.size()) + " bins, " +
                 std::to_string(bin_bits) + " bits per bin, " +
                 std::to_string(cfg_.ibf.hash_functions) + " hash functions, " +
                 "target FPR=" + std::to_string(cfg_.ibf.fpr) + ").");
}

#if defined(LNCRNA_MERS_HAS_HIBF)
/*
* @fn build_hibf
* @brief Builds a hierarchical interleaved Bloom filter from the reference fragments.
* @signature void ReferenceIndex::build_hibf(std::vector<seqan3::dna5_vector> const & fragments);
* @param fragments: DNA fragments to insert into the HIBF.
* @throws std::runtime_error when HIBF configuration validation fails.
* @return None.
*/
template <typename sequence_t>
void ReferenceIndex<sequence_t>::build_hibf(std::vector<sequence_t> const & fragments)
{
    auto hash_view = seqan3::views::kmer_hash(seqan3::ungapped{static_cast<uint8_t>(cfg_.kmer_size)});

    auto input_fn = [&](std::size_t const user_bin_id, seqan::hibf::insert_iterator && it)
    {
        for (auto const hash : fragments[user_bin_id] | hash_view)
            it = static_cast<uint64_t>(hash);
    };

    seqan::hibf::config hibf_cfg{};
    hibf_cfg.input_fn = input_fn;
    hibf_cfg.number_of_user_bins = fragments.size();
    hibf_cfg.number_of_hash_functions = cfg_.hibf.hash_functions;
    hibf_cfg.maximum_fpr = cfg_.hibf.maximum_fpr;
    hibf_cfg.relaxed_fpr = cfg_.hibf.relaxed_fpr;
    hibf_cfg.threads = cfg_.hibf.threads == 0 ? cfg_.threads : cfg_.hibf.threads;
    hibf_cfg.sketch_bits = static_cast<uint8_t>(cfg_.hibf.sketch_bits);
    hibf_cfg.tmax = cfg_.hibf.tmax;
    hibf_cfg.empty_bin_fraction = cfg_.hibf.empty_bin_fraction;
    hibf_cfg.alpha = cfg_.hibf.alpha;
    hibf_cfg.max_rearrangement_ratio = cfg_.hibf.max_rearrangement_ratio;
    hibf_cfg.disable_estimate_union = cfg_.hibf.disable_estimate_union;
    hibf_cfg.disable_rearrangement = cfg_.hibf.disable_rearrangement;
    hibf_cfg.validate_and_set_defaults();

    hibf_ = std::make_unique<seqan::hibf::hierarchical_interleaved_bloom_filter>(hibf_cfg);

    Logger::print_stdout("Built HIBF for reference '" + ref_name_ + "'", true);
    Logger::info("Built HIBF for reference '" + ref_name_ + "' (" +
                 std::to_string(fragments.size()) + " user bins, " +
                 std::to_string(hibf_cfg.number_of_hash_functions) + " hash functions, " +
                 "maximum_fpr=" + std::to_string(hibf_cfg.maximum_fpr) +
                 ", relaxed_fpr=" + std::to_string(hibf_cfg.relaxed_fpr) +
                 ", threads=" + std::to_string(hibf_cfg.threads) + ").");
}
#endif

template class ReferenceIndex<seqan3::dna5_vector>;
template class ReferenceIndex<seqan3::dna4_vector>;
