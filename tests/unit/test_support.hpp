#pragma once

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <unistd.h>

#include <seqan3/alphabet/concept.hpp>

namespace lncrna_test
{

namespace fs = std::filesystem;

/*
* @class TempDir
* @brief Creates a unique scratch directory for one test and removes it on destruction.
*/
class TempDir
{
public:
    TempDir()
    {
        auto pattern = (fs::temp_directory_path() / "lncrna_mers_gtest_XXXXXX").string();
        std::vector<char> buffer(pattern.begin(), pattern.end());
        buffer.push_back('\0');
        if (mkdtemp(buffer.data()) == nullptr)
            throw std::runtime_error("Failed to create temporary test directory.");
        path_ = buffer.data();
    }

    ~TempDir()
    {
        std::error_code ec;
        fs::remove_all(path_, ec);
    }

    TempDir(TempDir const &) = delete;
    TempDir & operator=(TempDir const &) = delete;

    [[nodiscard]] fs::path const & path() const noexcept
    {
        return path_;
    }

    [[nodiscard]] fs::path operator/(fs::path const & child) const
    {
        return path_ / child;
    }

private:
    fs::path path_;
};

inline void write_text(fs::path const & path, std::string const & text)
{
    std::ofstream out(path, std::ios::binary);
    if (!out)
        throw std::runtime_error("Failed to create file: " + path.string());
    out << text;
}

inline std::string read_text(fs::path const & path)
{
    std::ifstream in(path, std::ios::binary);
    if (!in)
        throw std::runtime_error("Failed to read file: " + path.string());
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

using FastaRecords = std::vector<std::pair<std::string, std::string>>;

inline void write_fasta(fs::path const & path, FastaRecords const & records)
{
    std::string text;
    for (auto const & [id, sequence] : records)
        text += '>' + id + '\n' + sequence + '\n';
    write_text(path, text);
}

template <typename sequence_t>
std::string to_string(sequence_t const & sequence)
{
    std::string out;
    out.reserve(sequence.size());
    for (auto const base : sequence)
        out.push_back(seqan3::to_char(base));
    return out;
}

template <typename sequence_t>
sequence_t make_sequence(std::string const & text)
{
    using alphabet_t = std::ranges::range_value_t<sequence_t>;
    sequence_t out;
    out.reserve(text.size());
    for (char const c : text)
        out.push_back(seqan3::assign_char_to(c, alphabet_t{}));
    return out;
}

template <typename sequence_t>
std::vector<sequence_t> make_sequences(std::vector<std::string> const & texts)
{
    std::vector<sequence_t> out;
    out.reserve(texts.size());
    for (auto const & text : texts)
        out.push_back(make_sequence<sequence_t>(text));
    return out;
}

} // namespace lncrna_test
