// Chemfiles, a modern library for chemistry file reading and writing
// Copyright (C) Guillaume Fraux and contributors -- BSD license

#include "catch.hpp"
#include "helpers.hpp"
#include "chemfiles/files/MemoryFile.hpp"
#include "chemfiles/files/MemoryBuffer.hpp"
#include "chemfiles/Error.hpp"

#include <limits>
using namespace chemfiles;

const auto TEST_DATA = std::string(
R"(This is
a test
for the memory file
class!
)");

TEST_CASE("Reading from files in memory") {
    SECTION("Basic reading functionalities") {
        auto buffer = std::make_shared<MemoryBuffer>(TEST_DATA.data(), TEST_DATA.size());
        auto file = TextFile(buffer, File::READ, File::DEFAULT);

        CHECK(file.readline() == "This is");
        CHECK(file.readline() == "a test");
        CHECK(file.readline() == "for the memory file");
        CHECK(file.readline() == "class!");
        CHECK(file.readline() == ""); // Need to go past the end to get eol
        CHECK(file.eof());

        file.rewind();
        CHECK(file.readline() == "This is");
        CHECK(file.readline() == "a test");

        file.rewind();
        CHECK(file.tellpos() == 0);
        file.readline();
        file.readline();
        CHECK(file.tellpos() == 15);
        file.seekpos(35);
        CHECK(file.readline() == "class!");

        // Count lines
        file.rewind();
        size_t lines = 0;
        while (!file.eof()) {
            file.readline();
            lines++;
        }

        CHECK(lines == 5);
        CHECK(file.eof());

        file.seekpos(6);
        CHECK(file.tellpos() == 6);
        CHECK(file.readline() == "s");

        file.seekpos(5);
        CHECK(file.tellpos() == 5);
        CHECK(file.readline() == "is");
        CHECK(file.readline() == "a test");
        CHECK(file.tellpos() == 15);

        file.seekpos(100); // go past the end
        CHECK_FALSE(file.eof());

        CHECK(file.readline() == "");
        CHECK(file.eof());

        file.rewind();
        CHECK_FALSE(file.eof());

        CHECK_THROWS_WITH(
            file.print("JUNK"),
            "cannot write to a memory file unless it is opened in write mode"
        );

        // Note that a large file is tested with the text-based formats!
        // This way, we can be sure the file works with buffers greater than
        // 8192 in size
    }
}

TEST_CASE("Write to files in memory") {
    SECTION("Basic writing functionalities") {
        // Size 6 as this is the minimal size needed to store "Test\n"
        auto buffer = std::make_shared<MemoryBuffer>(6);
        auto file = TextFile(buffer, File::WRITE, File::DEFAULT);
        CHECK(file.tellpos() == buffer->size());
        CHECK(buffer->size() == 0);
        CHECK(buffer->capacity() == 6);

        file.print("Test\n");
        CHECK(std::string(buffer->data(), buffer->size()) == "Test\n");
        CHECK(std::strlen(buffer->data()) == buffer->size());
        CHECK(file.tellpos() == buffer->size());
        CHECK(buffer->size() == 5);
        CHECK(buffer->capacity() == 6);

        // Check reallocation (more than twice the previous size)
        file.print("JUNKJUNKJUNKJUNKJUNK");
        CHECK(std::string(buffer->data(), buffer->size()) == "Test\nJUNKJUNKJUNKJUNKJUNK");
        CHECK(std::strlen(buffer->data()) == buffer->size());
        CHECK(file.tellpos() == buffer->size());
        CHECK(buffer->size() == 25);
        // 6 -> 12 -> 24 doubling, the extra 24 bytes give 30 in total
        CHECK(buffer->capacity() == 30);

        CHECK_THROWS_WITH(
            file.seekpos(5),
            "cannot seek a memory file unless it is opened in read mode"
        );

        CHECK_THROWS_WITH(
            file.readline(),
            "cannot read a memory file unless it is opened in read mode"
        );
    }

    SECTION("Writing to a compressed memory file") {
        // This currently is not supported
        auto buffer = std::make_shared<MemoryBuffer>(4096);
        CHECK_THROWS_WITH(
            TextFile(buffer, File::WRITE, File::GZIP),
            "writing to a compressed memory file is not supported"
        );

        CHECK_THROWS_WITH(
            TextFile(buffer, File::WRITE, File::LZMA),
            "writing to a compressed memory file is not supported"
        );

        CHECK_THROWS_WITH(
            TextFile(buffer, File::WRITE, File::BZIP2),
            "writing to a compressed memory file is not supported"
        );
    }

    SECTION("Appending to a memory file") {
        // This currently is not supported
        auto buffer = std::make_shared<MemoryBuffer>(4096);
        CHECK_THROWS_WITH(
            TextFile(buffer, File::APPEND, File::DEFAULT),
            "cannot append (mode 'a') to a memory file"
        );
    }
}

TEST_CASE("Write at an offset in MemoryBuffer") {
    auto buffer = MemoryBuffer(4);
    CHECK(buffer.size() == 0);
    CHECK(buffer.data()[0] == 0);

    SECTION("writing past the end leaves a gap") {
        CHECK_THROWS_WITH(
            buffer.write_at(1, "a", 1),
            "can not write at offset 1 in a MemoryBuffer of size 0, this would leave a gap"
        );
        CHECK(buffer.size() == 0);
    }

    SECTION("writing exactly at the end extends the buffer") {
        buffer.write_at(0, "abc", 3);
        CHECK(buffer.size() == 3);
        CHECK(buffer.data()[3] == 0);

        buffer.write_at(3, "de", 2);
        CHECK(buffer.size() == 5);
        CHECK(std::string(buffer.data(), buffer.size()) == "abcde");
        CHECK(buffer.data()[5] == 0);
    }

    SECTION("overwriting in the middle keeps the size") {
        buffer.write_at(0, "abcde", 5);
        buffer.write_at(1, "XY", 2);
        CHECK(buffer.size() == 5);
        CHECK(std::string(buffer.data(), buffer.size()) == "aXYde");
        CHECK(buffer.data()[5] == 0);
    }

    SECTION("overwriting past the end extends the buffer") {
        buffer.write_at(0, "abcde", 5);
        buffer.write_at(4, "ZWV", 3);
        CHECK(buffer.size() == 7);
        CHECK(std::string(buffer.data(), buffer.size()) == "abcdZWV");
        CHECK(buffer.data()[7] == 0);
    }

    SECTION("a write ending at the capacity grows the buffer") {
        const auto capacity = buffer.capacity();
        CHECK(capacity == 4);

        // ends at capacity - 1, no growth needed
        buffer.write_at(0, "abc", 3);
        CHECK(buffer.capacity() == capacity);
        CHECK(buffer.data()[3] == 0);

        // ends at the capacity, the NULL byte needs more room: 4 -> 8
        buffer.write_at(3, "d", 1);
        CHECK(buffer.capacity() == 8);
        CHECK(buffer.size() == 4);
        CHECK(std::string(buffer.data(), buffer.size()) == "abcd");
        CHECK(buffer.data()[4] == 0);

        // a write much larger than the capacity
        auto data = std::string(20, 'x');
        buffer.write_at(4, data.data(), data.size());
        CHECK(buffer.size() == 24);
        CHECK(buffer.capacity() > buffer.size());
        CHECK(buffer.data()[24] == 0);
    }

    SECTION("read-only buffers can not be written to") {
        const char content[] = "0123";
        auto read_only = MemoryBuffer(content, 4);

        CHECK_THROWS_WITH(read_only.write_at(0, "a", 1), "can not write to read-only MemoryBuffer");
        CHECK_THROWS_WITH(read_only.write_at(4, "a", 1), "can not write to read-only MemoryBuffer");
        CHECK(std::string(read_only.data(), read_only.size()) == "0123");
    }

    SECTION("sizes that overflow are rejected") {
        buffer.write_at(0, "abc", 3);
        const char data[] = "a";
        // the data is never read, the size is checked first
        CHECK_THROWS_AS(buffer.write(data, std::numeric_limits<size_t>::max()), FileError);
        CHECK_THROWS_AS(buffer.write_at(3, data, std::numeric_limits<size_t>::max() - 2), FileError);
        CHECK_THROWS_AS(buffer.write_at(0, data, std::numeric_limits<size_t>::max()), FileError);
        CHECK(buffer.size() == 3);
        CHECK(std::string(buffer.data(), buffer.size()) == "abc");
    }
}

TEST_CASE("MemoryBuffer growth when the data fills the capacity") {
    // the trailing NULL byte must always fit, so a write making the size equal
    // to the capacity grows the buffer
    SECTION("a single write that fills the buffer") {
        auto buffer = MemoryBuffer(4);
        buffer.write("abcd", 4);
        CHECK(buffer.size() == 4);
        CHECK(buffer.capacity() == 8);
        CHECK(buffer.data()[4] == 0);
        CHECK(std::string(buffer.data(), buffer.size()) == "abcd");
    }

    SECTION("a write filling the buffer after a previous write") {
        auto buffer = MemoryBuffer(4);
        buffer.write("ab", 2);
        CHECK(buffer.capacity() == 4);
        buffer.write("cd", 2);
        CHECK(buffer.size() == 4);
        CHECK(buffer.capacity() == 8);
        CHECK(buffer.data()[4] == 0);
    }
}
