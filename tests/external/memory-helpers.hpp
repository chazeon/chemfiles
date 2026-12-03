// Chemfiles, a modern library for chemistry file reading and writing
// Copyright (C) Guillaume Fraux and contributors -- BSD license

#ifndef CHEMFILES_TESTS_MEMORY_HELPERS_HPP
#define CHEMFILES_TESTS_MEMORY_HELPERS_HPP

#include <string>
#include <vector>

#include "catch.hpp"
#include "helpers.hpp"
#include "chemfiles.hpp"

// Header-only so that tests using it do not need to link chemfiles through
// the test helpers library.

/// Compare two frames, read from the file and from memory
inline void check_frames_match(const chemfiles::Frame& frame, const chemfiles::Frame& reference) {
    using namespace chemfiles;

    REQUIRE(frame.size() == reference.size());
    CHECK(frame.properties() == reference.properties());
    CHECK(frame.cell().shape() == reference.cell().shape());
    CHECK(approx_eq(frame.cell().lengths(), reference.cell().lengths()));
    CHECK(approx_eq(frame.cell().angles(), reference.cell().angles()));

    bool positions_match = true;
    for (size_t i = 0; i < frame.size(); ++i) {
        positions_match = positions_match && approx_eq(frame.positions()[i], reference.positions()[i]);
    }
    CHECK(positions_match);

    REQUIRE(static_cast<bool>(frame.velocities()) == static_cast<bool>(reference.velocities()));
    if (reference.velocities()) {
        const auto& velocities = *frame.velocities();
        const auto& velocities_ref = *reference.velocities();
        bool velocities_match = velocities.size() == velocities_ref.size();
        for (size_t i = 0; velocities_match && i < velocities.size(); ++i) {
            velocities_match = approx_eq(velocities[i], velocities_ref[i]);
        }
        CHECK(velocities_match);
    }

    const auto& topology = frame.topology();
    const auto& topology_ref = reference.topology();
    REQUIRE(topology.residues().size() == topology_ref.residues().size());
    REQUIRE(topology.bonds().size() == topology_ref.bonds().size());
    for (size_t i = 0; i < frame.size(); ++i) {
        CHECK(frame[i] == reference[i]);
    }
    for (size_t i = 0; i < topology.residues().size(); ++i) {
        CHECK(topology.residues()[i] == topology_ref.residues()[i]);
    }
    for (size_t i = 0; i < topology.bonds().size(); ++i) {
        CHECK(topology.bonds()[i] == topology_ref.bonds()[i]);
    }
}


inline void check_memory_read(const std::string& path, const std::string& format) {
    using namespace chemfiles;

    auto content = read_binary_file(path);
    const auto* data = reinterpret_cast<const char*>(content.data());

    // read every reference frame once, and compare all memory reads with them
    auto file = Trajectory(path);
    CHECK(file.size() > 0);
    std::vector<Frame> reference;
    for (size_t i = 0; i < file.size(); ++i) {
        reference.push_back(file.read_at(i));
    }

    // sequential reads from memory
    auto memory_file = Trajectory::memory_reader(data, content.size(), format);
    REQUIRE(memory_file.size() == file.size());
    for (size_t i = 0; i < reference.size(); ++i) {
        check_frames_match(memory_file.read(), reference[i]);
    }

    // random access from memory, in reverse order
    auto memory_random = Trajectory::memory_reader(data, content.size(), format);
    for (size_t i = reference.size(); i-- > 0;) {
        check_frames_match(memory_random.read_at(i), reference[i]);
    }

    // no compression in memory
    CHECK_THROWS_AS(Trajectory::memory_reader(data, content.size(), format + " / GZ"), FormatError);
}

inline size_t check_memory_write_frames(const std::vector<chemfiles::Frame>& frames, const std::string& format, const std::string& extension);

/// Write the first `max_frames` frames of the file at `path` to a file with the
/// given `extension` and to memory with `format`, and check that the file and
/// the memory buffer contain the same bytes. The memory buffer is then read
/// back. Returns the number of bytes written.
inline size_t check_memory_write(const std::string& path, const std::string& format, const std::string& extension, size_t max_frames = 5) {
    using namespace chemfiles;

    auto input = Trajectory(path);
    REQUIRE(input.size() > 0);
    std::vector<Frame> frames;
    for (size_t i = 0; i < input.size() && i < max_frames; ++i) {
        frames.push_back(input.read_at(i));
    }

    return check_memory_write_frames(frames, format, extension);
}

/// Write `frames` to a file with the given `extension` and to memory with
/// `format`, and check that the file and the memory buffer contain the same
/// bytes. The memory buffer is then read back. Returns the number of bytes
/// written.
inline size_t check_memory_write_frames(const std::vector<chemfiles::Frame>& frames, const std::string& format, const std::string& extension) {
    using namespace chemfiles;

    auto tmpfile = NamedTempPath(extension);
    auto file = Trajectory(tmpfile.path(), 'w');
    auto memory_file = Trajectory::memory_writer(format);
    for (const auto& frame : frames) {
        file.write(frame);
        memory_file.write(frame);
    }
    file.close();
    memory_file.close();

    auto content = read_binary_file(tmpfile.path());
    auto buffer = memory_file.memory_buffer();
    REQUIRE(buffer != nullopt);
    CHECK(std::string(buffer->begin(), buffer->end()) == std::string(content.begin(), content.end()));

    // read the memory buffer back, and compare with the file
    auto from_file = Trajectory(tmpfile.path());
    auto from_memory = Trajectory::memory_reader(buffer->data(), buffer->size(), format);
    REQUIRE(from_file.size() == frames.size());
    REQUIRE(from_memory.size() == frames.size());
    for (size_t i = 0; i < frames.size(); ++i) {
        check_frames_match(from_memory.read_at(i), from_file.read_at(i));
    }

    // compression is not supported in memory
    CHECK_THROWS_AS(Trajectory::memory_writer(format + " / GZ"), FormatError);

    return content.size();
}

#endif
