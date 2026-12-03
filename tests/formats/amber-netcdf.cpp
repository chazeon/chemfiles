// Chemfiles, a modern library for chemistry file reading and writing
// Copyright (C) Guillaume Fraux and contributors -- BSD license

#include <fstream>

#include "catch.hpp"
#include "helpers.hpp"
#include "memory-helpers.hpp"
#include "chemfiles.hpp"
using namespace chemfiles;

TEST_CASE("Read files in NetCDF format") {
    SECTION("Read one frame") {
        auto file = Trajectory("data/netcdf/water.nc");
        auto frame = file.read();
        CHECK(frame.size() == 297);
        CHECK_FALSE(frame.get("name"));
        // Check positions
        auto positions = frame.positions();
        CHECK(approx_eq(positions[0], Vector3D(0.4172191, 8.303366, 11.73717), 1e-4));
        CHECK(approx_eq(positions[296], Vector3D(6.664049, 11.61418, 12.96149), 1e-4));
        // Check time
        CHECK(approx_eq(frame.get("time")->as_double(), 2.02));
    }

    SECTION("Read more than one frame") {
        auto file = Trajectory("data/netcdf/water.nc");
        auto frame = file.read();
        frame = file.read();
        frame = file.read();
        CHECK(frame.size() == 297);
        CHECK_FALSE(frame.get("name"));

        auto positions = frame.positions();
        CHECK(approx_eq(positions[0], Vector3D(0.2990952, 8.31003, 11.72146), 1e-4));
        CHECK(approx_eq(positions[296], Vector3D(6.797599, 11.50882, 12.70423), 1e-4));
        CHECK(approx_eq(frame.get("time")->as_double(), 2.04));

        while (!file.done()) {
            frame = file.read();
        }
        positions = frame.positions();
        CHECK(approx_eq(positions[0], Vector3D(0.3185586, 8.776042, 11.8927), 1e-4));
        CHECK(approx_eq(positions[296], Vector3D(7.089802, 10.35007, 12.8159), 1e-4));
        CHECK(approx_eq(frame.get("time")->as_double(), 3.01));
    }

    SECTION("Missing unit cell") {
        auto file = Trajectory("data/netcdf/no-cell.nc");
        auto frame = file.read();
        CHECK(frame.size() == 1989);
        CHECK(frame.get("name").value() == "Cpptraj Generated trajectory");
        CHECK(frame.cell() == UnitCell());
    }

    SECTION("Scale factor") {
        auto file = Trajectory("data/netcdf/scaled_traj.nc");
        CHECK(file.size() == 26);
        auto frame = file.read_at(12);
        CHECK(frame.size() == 1938);
        CHECK_FALSE(frame.get("name"));

        auto cell = frame.cell();
        CHECK(cell.shape() == UnitCell::ORTHORHOMBIC);
        CHECK(approx_eq(cell.lengths(), 1.765 * Vector3D(60.9682, 60.9682, 0), 1e-4));

        auto positions = frame.positions();
        CHECK(approx_eq(positions[0], Vector3D(1.39, 1.39, 0) * 0.455, 1e-4));
        CHECK(approx_eq(positions[296], Vector3D(29.1, 37.41, 0) * 0.455, 1e-4));

        auto velocities = *frame.velocities();
        CHECK(approx_eq(velocities[1400], Vector3D(0.6854072, 0.09196011, 2.260214) * -0.856, 1e-4));
        CHECK(approx_eq(velocities[1600], Vector3D(-0.3342645, 0.322594, -2.446901) * -0.856, 1e-4));
    }

    SECTION("Netcdf v5") {
        auto file = Trajectory("data/netcdf/version-5.nc");
        CHECK(file.size() == 11);
        auto frame = file.read_at(2);
        CHECK(frame.size() == 1576);

        auto cell = frame.cell();
        CHECK(cell.shape() == UnitCell::ORTHORHOMBIC);
        CHECK(approx_eq(cell.lengths(), Vector3D(24, 23.38269, 0), 1e-4));

        auto positions = frame.positions();
        CHECK(approx_eq(positions[0], Vector3D(7.751209, 13.0018, 52.84197), 1e-4));
        CHECK(approx_eq(positions[1273], Vector3D(12.75, 22.08365, 0), 1e-4));
    }
}


TEST_CASE("Write files in NetCDF format") {
    auto check_frame = [](const Frame& frame) {
        CHECK(frame.get("name").value() == "Test Title 123");
        const auto& positions = frame.positions();
        CHECK(approx_eq(positions[0], {0, 0, 0}, 1e-6));
        CHECK(approx_eq(positions[1], {1, 2, 3}, 1e-6));
        CHECK(approx_eq(positions[2], {2, 4, 6}, 1e-6));
        CHECK(approx_eq(positions[3], {3, 6, 9}, 1e-6));

        auto velocities = frame.velocities().value();
        CHECK(approx_eq(velocities[0], {-3, -2, -1}, 1e-6));
        CHECK(approx_eq(velocities[1], {-3, -2, -1}, 1e-6));
        CHECK(approx_eq(velocities[2], {-3, -2, -1}, 1e-6));
        CHECK(approx_eq(velocities[3], {-3, -2, -1}, 1e-6));

        auto cell = frame.cell();
        CHECK(approx_eq(cell.lengths(), {2, 3, 4}, 1e-6));
        CHECK(approx_eq(cell.angles(), {80, 90, 120}, 1e-6));

        CHECK(approx_eq(frame.get("time")->as_double(), 10.0));
    };

    auto frame = Frame(UnitCell({2, 3, 4}, {80, 90, 120}));
    frame.set("name", "Test Title 123");
    frame.set("time", 10.0);
    frame.add_velocities();
    for(size_t i=0; i<4; i++) {
        auto d = static_cast<double>(i);
        frame.add_atom(
            Atom("X"),
            {1.0 * d, 2.0 * d, 3.0 * d},
            {-3, -2, -1}
        );
    }

    SECTION("Write new file") {
        auto tmpfile = NamedTempPath(".nc");

        auto file = Trajectory(tmpfile, 'w');
        file.write(frame);
        file.write(frame);
        file.close();

        file = Trajectory(tmpfile, 'r');
        CHECK(file.size() == 2);
        check_frame(file.read());
        check_frame(file.read());
    }

    SECTION("Append to existing file") {
        auto tmpfile = NamedTempPath(".nc");

        {
            auto file = Trajectory(tmpfile, 'w');
            file.write(frame);
        }

        {
            auto file = Trajectory(tmpfile, 'a');
            file.write(frame);
        }

        auto file = Trajectory(tmpfile, 'r');
        CHECK(file.size() == 2);
        check_frame(file.read());
        check_frame(file.read());
    }

    SECTION("Append to new file") {
        auto tmpfile = NamedTempPath(".nc");

        auto file = Trajectory(tmpfile, 'a');
        file.write(frame);
        file.write(frame);
        file.close();

        file = Trajectory(tmpfile, 'r');
        CHECK(file.size() == 2);
        check_frame(file.read());
        check_frame(file.read());
    }
}

TEST_CASE("Read Amber NetCDF files from memory") {
    check_memory_read("data/netcdf/water.nc", "Amber NetCDF");
    check_memory_read("data/netcdf/version-5.nc", "Amber NetCDF");
}

TEST_CASE("Read truncated Amber NetCDF files from memory") {
    auto content = read_binary_file("data/netcdf/water.nc");
    const auto* data = reinterpret_cast<const char*>(content.data());
    const auto size = content.size() / 2;

    auto filename = NamedTempPath(".nc");
    {
        std::ofstream file(filename, std::ios::binary);
        file.write(data, static_cast<std::streamsize>(size));
    }

    // read frames until the reader fails, and keep the frames read before
    struct Outcome {
        size_t failed_at;
        std::vector<Frame> frames;
    };
    auto read_until_failure = [](Trajectory& trajectory) {
        auto outcome = Outcome {0, {}};
        try {
            for (size_t i = 0; i < trajectory.size(); i++) {
                outcome.frames.push_back(trajectory.read_at(i));
                outcome.failed_at = i + 1;
            }
        } catch (const FileError&) {
            // expected: the data after the cut is missing
        }
        return outcome;
    };

    auto file = Trajectory(filename);
    REQUIRE(file.size() > 0);
    auto file_outcome = read_until_failure(file);

    auto memory = Trajectory::memory_reader(data, size, "Amber NetCDF");
    REQUIRE(memory.size() > 0);
    auto memory_outcome = read_until_failure(memory);

    // both readers fail at the same frame, after some frames were read
    CHECK(file_outcome.failed_at < file.size());
    CHECK(file_outcome.failed_at > 0);
    CHECK(memory_outcome.failed_at == file_outcome.failed_at);
    REQUIRE(memory_outcome.frames.size() == file_outcome.frames.size());
    for (size_t i = 0; i < file_outcome.frames.size(); i++) {
        check_frames_match(memory_outcome.frames[i], file_outcome.frames[i]);
    }
}

TEST_CASE("Invalid Amber NetCDF conventions from memory") {
    auto water = read_binary_file("data/netcdf/water.nc");
    const auto* water_data = reinterpret_cast<const char*>(water.data());
    auto restart = read_binary_file("data/netcdf/water.ncrst");
    const auto* restart_data = reinterpret_cast<const char*>(restart.data());

    // an AMBER file is not an AMBERRESTART file, and vice versa
    auto filename = NamedTempPath(".nc");
    {
        std::ofstream file(filename, std::ios::binary);
        file.write(water_data, static_cast<std::streamsize>(water.size()));
    }
    CHECK_THROWS_AS(Trajectory(filename, 'r', "Amber Restart"), FormatError);
    CHECK_THROWS_WITH(
        Trajectory::memory_reader(water_data, water.size(), "Amber Restart"),
        "invalid Amber NetCDF file at '<in memory>': expected 'AMBERRESTART' convention"
    );

    auto restart_filename = NamedTempPath(".ncrst");
    {
        std::ofstream file(restart_filename, std::ios::binary);
        file.write(restart_data, static_cast<std::streamsize>(restart.size()));
    }
    CHECK_THROWS_AS(Trajectory(restart_filename, 'r', "Amber NetCDF"), FormatError);
    CHECK_THROWS_WITH(
        Trajectory::memory_reader(restart_data, restart.size(), "Amber NetCDF"),
        "invalid Amber NetCDF file at '<in memory>': expected 'AMBER' convention"
    );
}

TEST_CASE("Amber NetCDF memory writer and compression errors") {
    CHECK_THROWS_WITH(
        Trajectory::memory_writer("Amber NetCDF"),
        "the Amber NetCDF format cannot write to memory"
    );
    CHECK_THROWS_AS(Trajectory::memory_writer("Amber NetCDF"), FormatError);

    auto content = read_binary_file("data/netcdf/water.nc");
    const auto* data = reinterpret_cast<const char*>(content.data());
    CHECK_THROWS_AS(Trajectory::memory_reader(data, content.size(), "Amber NetCDF / GZ"), FormatError);

    // real gzip data is rejected by the compression check, not by the NetCDF parser
    const auto gzip = std::string("\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\x03", 10);
    CHECK_THROWS_WITH(
        Trajectory::memory_reader(gzip.data(), gzip.size(), "Amber NetCDF / GZ"),
        "compression is not supported with NetCDF format"
    );
}

TEST_CASE("Read compressed Amber NetCDF files from memory") {
    auto content = read_binary_file("data/netcdf/water.nc");
    const auto* data = reinterpret_cast<const char*>(content.data());
    CHECK_THROWS_AS(Trajectory::memory_reader(data, content.size(), "Amber NetCDF / GZ"), FormatError);
}
