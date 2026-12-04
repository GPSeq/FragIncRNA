#include "sha256.hpp"

#include <gtest/gtest.h>

#include <string>

namespace
{

using fraglncrna::Sha256;

std::string digest(std::string const & text)
{
    Sha256 hash;
    hash.update(text);
    return hash.hex_digest();
}

// Test vectors from FIPS 180-4 / NIST CSRC examples.
TEST(Sha256Test, HashesEmptyInput)
{
    EXPECT_EQ(Sha256{}.hex_digest(), "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
}

TEST(Sha256Test, HashesSingleBlockMessage)
{
    EXPECT_EQ(digest("abc"), "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
}

TEST(Sha256Test, HashesMessageRequiringExtraPaddingBlock)
{
    EXPECT_EQ(digest("abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq"),
              "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1");
}

TEST(Sha256Test, HashesTwoBlockMessage)
{
    EXPECT_EQ(digest("abcdefghbcdefghicdefghijdefghijkefghijklfghijklmghijklmnhijklmno"
                     "ijklmnopjklmnopqklmnopqrlmnopqrsmnopqrstnopqrstu"),
              "cf5b16a778af8380036ce59e7b0492370b249b11e8f07a51afac45037afee9d1");
}

TEST(Sha256Test, HashesExactlyOneBlock)
{
    EXPECT_EQ(digest(std::string(64, 'a')), "ffe054fe7ae0cb6dc65c3af9b61d5209f439851db43d0ba5997337df154668eb");
}

TEST(Sha256Test, HashesOneMillionCharacters)
{
    EXPECT_EQ(digest(std::string(1000000, 'a')), "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0");
}

TEST(Sha256Test, ByteAndStringUpdatesAreEquivalent)
{
    Sha256 by_byte;
    for (unsigned char const byte : std::string{"abc"})
        by_byte.update(byte);

    EXPECT_EQ(by_byte.hex_digest(), digest("abc"));
}

TEST(Sha256Test, IncrementalUpdatesMatchOneShot)
{
    std::string const text(200, 'x');
    Sha256 incremental;
    incremental.update(std::string_view{text}.substr(0, 63));
    incremental.update(std::string_view{text}.substr(63, 70));
    incremental.update(std::string_view{text}.substr(133));

    EXPECT_EQ(incremental.hex_digest(), digest(text));
}

TEST(Sha256Test, DigestDoesNotConsumeState)
{
    Sha256 hash;
    hash.update("ab");
    auto const partial = hash.hex_digest();

    EXPECT_EQ(partial, hash.hex_digest());
    EXPECT_EQ(partial, digest("ab"));

    hash.update("c");
    EXPECT_EQ(hash.hex_digest(), digest("abc"));
}

} // namespace
