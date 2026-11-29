// Chemfiles, a modern library for chemistry file reading and writing
// Copyright (C) Guillaume Fraux and contributors -- BSD license
#include <string>

#include "catch.hpp"

#include "chemfiles.hpp"
#include "helpers.hpp"
using namespace chemfiles;

// {wrapped, scaled_wrapped, unwrapped, scaled_unwrapped}.lammpstrj
// are based on the same simulation and contain therefore the same unwrapped positions
static void check_pos_representation(Trajectory& file) {
    CHECK(file.size() == 11);

    Frame frame = file.read();
    CHECK(frame.size() == 7751);

    CHECK(frame.cell().shape() == UnitCell::ORTHORHOMBIC);
    CHECK(approx_eq(frame.cell().lengths(), Vector3D(35.7, 35.7, 92.82), 1e-2));
    CHECK(approx_eq(frame.cell().angles(), Vector3D(90.0, 90.0, 90.0), 1e-2));

    auto positions = frame.positions();
    CHECK(approx_eq(positions[5000], Vector3D(12.2614, 7.76219, -13.0444), 1e-3));
    CHECK(approx_eq(positions[7000], Vector3D(15.7755, 15.7059, 20.9502), 1e-3));

    auto velocities = *frame.velocities();
    CHECK(approx_eq(velocities[5000], Vector3D(-0.000273223, 0.000143908, -0.000557713), 1e-7));
    CHECK(approx_eq(velocities[7000], Vector3D(-0.000466344, 0.000701151, 0.000430329), 1e-7));

    CHECK(approx_eq(frame[5000].charge(), 0.5564));
    CHECK(frame[5000].type() == "2");
    CHECK(frame[5000].name() == "C");

    CHECK(frame.get("is_unwrapped").value().as_bool());

    frame = file.read_at(5);
    CHECK(frame.size() == 7751);

    positions = frame.positions();
    CHECK(approx_eq(positions[5000], Vector3D(4.33048, 4.23699, -2.29954), 1e-3));
    CHECK(approx_eq(positions[7000], Vector3D(15.9819, 21.1517, 8.12739), 1e-3));

    velocities = *frame.velocities();
    CHECK(approx_eq(velocities[5000], Vector3D(-0.00404259, -0.000939097, 0.0152453), 1e-7));
    CHECK(approx_eq(velocities[7000], Vector3D(0.00122365, 0.0100476, -0.0167459), 1e-7));

    CHECK(frame.get("is_unwrapped").value().as_bool());

    CHECK_THROWS_AS(file.read_at(11), FileError);
}

TEST_CASE("Read files in LAMMPS Atom format") {
    SECTION("Polymer") {
        auto file = Trajectory("data/lammps/polymer.lammpstrj");
        Frame frame = file.read();
        double eps = 1e-3;

        CHECK(frame.size() == 1714);
        auto positions = frame.positions();
        CHECK(approx_eq(positions[0], Vector3D(51.8474, 100.348, 116.516), eps));
        // this one has a non zero image index (1 0 0)
        CHECK(approx_eq(positions[1189], Vector3D(116.829, 91.2404, 79.8858), eps));
        // this one has a non zero image index (2 1 -3)
        CHECK(approx_eq(positions[1327], Vector3D(173.311, 87.853, 109.417), eps));

        CHECK(frame.get("is_unwrapped").value().as_bool());
    }

    SECTION("NaCl") {
        auto file = Trajectory("data/lammps/nacl.lammpstrj");
        Frame frame = file.read();

        CHECK(frame.size() == 512);
        auto positions = frame.positions();
        CHECK(approx_eq(positions[0], Vector3D(0.0, 0.0, 0.0), 1e-3));
        CHECK(approx_eq(positions[222], Vector3D(14.1005, 0.0, 8.4603), 1e-3));

        auto velocities = *frame.velocities();
        CHECK(approx_eq(velocities[0], Vector3D(-0.00258494, 0.00270859, -0.00314039), 1e-7));
        CHECK(approx_eq(velocities[222], Vector3D(-0.00466812, -0.00196397, -0.000147051), 1e-7));

        CHECK(!frame.get("is_unwrapped").value().as_bool());

        frame = file.read_at(5);
        CHECK(frame.size() == 512);
        positions = frame.positions();

        CHECK(approx_eq(positions[0], Vector3D(0.095924, -0.0222584, -0.0152489), 1e-3));
        CHECK(approx_eq(positions[222], Vector3D(14.0788, 0.0954186, 8.56453), 1e-3));

        frame = file.read_at(0); // read a previous step
        CHECK(frame.size() == 512);
        positions = frame.positions();
        CHECK(approx_eq(positions[0], Vector3D(0.0, 0.0, 0.0), 1e-3));
        CHECK(approx_eq(positions[222], Vector3D(14.1005, 0.0, 8.4603), 1e-3));

        CHECK_THROWS_AS(file.read_at(6), FileError);
    }

    SECTION("Wrapped Coordinates") {
        auto file = Trajectory("data/lammps/wrapped.lammpstrj");
        check_pos_representation(file);
    }

    SECTION("Scaled Wrapped Coordinates") {
        auto file = Trajectory("data/lammps/scaled_wrapped.lammpstrj");
        check_pos_representation(file);
    }

    SECTION("Unrapped Coordinates") {
        auto file = Trajectory("data/lammps/unwrapped.lammpstrj");
        check_pos_representation(file);
    }

    SECTION("Scaled Unrapped Coordinates") {
        auto file = Trajectory("data/lammps/scaled_unwrapped.lammpstrj");
        check_pos_representation(file);
    }

    SECTION("Position Representation") {
        auto file = Trajectory("data/lammps/detect_best_pos_repr.lammpstrj");
        CHECK(file.size() == 5);

        Frame frame = file.read();
        CHECK(frame.size() == 854);
        CHECK(frame.index() == 0);
        CHECK(frame.get("simulation_step")->as_double() == 100000);
        CHECK(approx_eq((*frame.get("time")).as_double(), 25e9, 1e-6));
        auto positions = frame.positions();

        CHECK(approx_eq(positions[679], Vector3D(1.47679, -25.2886, 2.38234), 1e-3));
        CHECK(approx_eq(positions[764], Vector3D(-256.58, 117.368, 1.9654), 1e-3));

        CHECK(frame.get("is_unwrapped").value().as_bool());

        frame = file.read();
        CHECK(frame.size() == 854);
        CHECK(frame.index() == 1);
        CHECK(frame.get("simulation_step")->as_double() == 101000);
        CHECK(!frame.get("time"));
        positions = frame.positions();

        CHECK(frame.cell().shape() == UnitCell::ORTHORHOMBIC);
        CHECK(approx_eq(frame.cell().lengths(), Vector3D(60.0, 60.0, 250.0), 1e-2));
        CHECK(approx_eq(frame.cell().angles(), Vector3D(90.0, 90.0, 90.0), 1e-2));

        CHECK(approx_eq(positions[683], Vector3D(-43.3683, 322.948, 208.063), 1e-3));
        CHECK(approx_eq(positions[828], Vector3D(150.083, -135.113, 189.641), 1e-3));

        CHECK(frame.get("is_unwrapped").value().as_bool());

        frame = file.read();
        CHECK(frame.size() == 856);
        CHECK(frame.index() == 2);
        CHECK(frame.get("simulation_step")->as_double() == 102000);

        positions = frame.positions();
        CHECK(approx_eq(positions[747], Vector3D(-158.317, 142.593, 2.11392), 1e-3));
        CHECK(approx_eq(positions[799], Vector3D(224.784, -167.878, 39.3765), 1e-3));

        CHECK(frame.get("is_unwrapped").value().as_bool());

        frame = file.read();
        CHECK(frame.size() == 856);
        CHECK(frame.index() == 3);
        CHECK(frame.get("simulation_step")->as_double() == 103000);

        positions = frame.positions();
        CHECK(approx_eq(positions[735], Vector3D(67.2657, 30.0627, 2.1141), 1e-3));
        CHECK(approx_eq(positions[775], Vector3D(125.347, -82.3507, 46.611), 1e-3));

        CHECK(frame.get("is_unwrapped").value().as_bool());

        frame = file.read();
        CHECK(frame.size() == 856);
        CHECK(frame.index() == 4);
        CHECK(frame.get("simulation_step")->as_double() == 104000);

        positions = frame.positions();
        CHECK(approx_eq(positions[652], Vector3D(-188.131, 96.0777, 196.23), 1e-3));
        CHECK(approx_eq(positions[838], Vector3D(-33.6068, -50.5113, 209.306), 1e-3));

        CHECK(frame.get("is_unwrapped").value().as_bool());

        CHECK_THROWS_AS(file.read(), FileError);
    }

    SECTION("Atom Properties") {
        auto file = Trajectory("data/lammps/properties.lammpstrj");
        CHECK(file.size() == 4);

        Frame frame = file.read();
        CHECK(frame.size() == 4000);
        CHECK(frame.index() == 0);
        CHECK(frame.get("simulation_step")->as_double() == 0);
        CHECK(!frame.velocities());
        auto positions = frame.positions();

        CHECK(approx_eq(positions[390], Vector3D(10.4004,12.4805, 0.693361), 1e-3));
        CHECK(approx_eq(positions[789], Vector3D(10.4004,13.1739, 1.38672), 1e-3));

        CHECK(approx_eq(frame[390].get("c_stress[6]")->as_double(), -1.38816, 1e-3));
        CHECK(approx_eq(frame[390].get("v_sq_pos")->as_double(), 264.412, 1e-3));
        CHECK(approx_eq(frame[390].get("i_flag")->as_double(), 1.0, 1e-12));
        CHECK(approx_eq(frame[789].get("c_stress[1]")->as_double(), -59.7086, 1e-3));
        CHECK(approx_eq(frame[789].get("v_sq_pos")->as_double(), 283.642, 1e-3));
        CHECK(approx_eq(frame[789].get("i_flag")->as_double(), 0.0, 1e-12));

        CHECK(!frame.get("is_unwrapped").value().as_bool());

        frame = file.read_at(3);
        CHECK(frame.size() == 4000);
        CHECK(frame.index() == 3);
        CHECK(frame.get("simulation_step")->as_double() == 300);
        CHECK(!frame.velocities());
        positions = frame.positions();

        CHECK(approx_eq(positions[2988], Vector3D(9.71147, 5.5884, 9.71147), 1e-3));
        CHECK(approx_eq(positions[3905], Vector3D(9.01993, 10.4242, 12.4797), 1e-3));

        CHECK(approx_eq(frame[2988].get("c_stress[5]")->as_double(), 12.9949, 1e-3));
        CHECK(approx_eq(frame[2988].get("v_sq_pos")->as_double(), 219.855, 1e-3));
        CHECK(approx_eq(frame[2988].get("i_flag")->as_double(), 1.0, 1e-12));
        CHECK(approx_eq(frame[3905].get("c_stress[2]")->as_double(), -67.6015, 1e-3));
        CHECK(approx_eq(frame[3905].get("v_sq_pos")->as_double(), 345.766, 1e-3));
        CHECK(approx_eq(frame[3905].get("i_flag")->as_double(), 0.0, 1e-12));

        CHECK(!frame.get("is_unwrapped").value().as_bool());
    }

    SECTION("Errors") {
        // ITEM: TIMESTEP issues
        auto file = Trajectory("data/lammps/bad/timestep-no-item.lammpstrj");
        CHECK_THROWS_WITH(file.read(), "can not read next step as LAMMPS format: expected an ITEM entry");

        file = Trajectory("data/lammps/bad/timestep-item-name.lammpstrj");
        CHECK_THROWS_WITH(file.read(), "can not read next step as LAMMPS format: expected 'TIMESTEP' got 'DUMMY'");

        // ITEM: BOX BOUNDS issues
        CHECK_THROWS_WITH(
            Trajectory("data/lammps/bad/box-not-item.lammpstrj"),
            "expected 'ITEM: BOX BOUNDS' after the number of atoms in LAMMPS trajectory, got 'DUMMY'"
        );
        CHECK_THROWS_WITH(
            Trajectory("data/lammps/bad/box-item-name.lammpstrj"),
            "expected 'ITEM: BOX BOUNDS' after the number of atoms in LAMMPS trajectory, got 'ITEM: DUMMY'"
        );

        file = Trajectory("data/lammps/bad/box-not-numbers.lammpstrj");
        CHECK(file.size() == 3);
        CHECK_THROWS_WITH(
            file.read(),
            "can not read box header in LAMMPS format: incomplete box dimensions in LAMMPS format, expected 2 but got 1"
        );
        CHECK_THROWS_WITH(
            file.read_at(1),
            "can not read box header in LAMMPS format: incomplete box dimensions in LAMMPS format, expected 2 but got 1"
        );
        // read a step after an exception was thrown
        CHECK_THROWS_WITH(
            file.read(),
            "can not read box header in LAMMPS format: incomplete box dimensions in LAMMPS format, expected 2 but got 1"
        );

        file = Trajectory("data/lammps/bad/box-wrong-size.lammpstrj");
        CHECK(file.size() == 3);
        CHECK_THROWS_WITH(
            file.read(),
            "can not read box header in LAMMPS format: incomplete box dimensions in LAMMPS format, expected 3 but got 2"
        );
        CHECK_THROWS_WITH(
            file.read_at(1),
            "can not read box header in LAMMPS format: incomplete box dimensions in LAMMPS format, expected 3 but got 2"
        );
        // read a step after an exception was thrown
        CHECK_THROWS_WITH(
            file.read(),
            "can not read box header in LAMMPS format: incomplete box dimensions in LAMMPS format, expected 3 but got 2"
        );

        // ITEM: ATOMS issues
        CHECK_THROWS_WITH(
            Trajectory("data/lammps/bad/atom-no-item.lammpstrj"),
            "could not read atom header for LAMMPS trajectory in this line: 'DUMMY'"
        );

        CHECK_THROWS_WITH(
            Trajectory("data/lammps/bad/atom-item-name.lammpstrj"),
            "could not read atom header for LAMMPS trajectory in this line: 'ITEM: DUMMY'"
        );

        file = Trajectory("data/lammps/bad/atom-too-many-fields.lammpstrj");
        CHECK_THROWS_WITH(
            file.read(),
            "LAMMPS atom line has wrong number of fields: expected 5 got 6"
        );

        file = Trajectory("data/lammps/bad/atom-duplicated-id.lammpstrj");
        CHECK_THROWS_WITH(
            file.read(),
            "found atoms with the same ID in LAMMPS format: 2 is already present"
        );

        CHECK_THROWS_WITH(
            Trajectory("data/lammps/bad/items-after-atoms.lammpstrj"),
            "could not find 'ITEM: NUMBER OF ATOMS' in LAMMPS trajectory"
        );
    }
}

// A snapshot of `natoms` atoms, with the rows given after the ATOMS header
static std::string id_snapshot(size_t natoms, const std::string& columns, const std::string& rows) {
    return "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n" + std::to_string(natoms) +
           "\nITEM: BOX BOUNDS pp pp pp\n0 1000\n0 1000\n0 1000\nITEM: ATOMS " + columns +
           "\n" + rows;
}

TEST_CASE("Read LAMMPS atoms whose IDs are not 1..N") {
    SECTION("A group dump: the atoms are ordered by their IDs, which start after 1") {
        // a group of three atoms out of a larger system: their IDs are 101 to 400 in the file
        auto content = id_snapshot(3, "id type x y z", "250 1 2 2 2\n101 1 0 0 0\n399 1 4 4 4\n");
        auto file = Trajectory::memory_reader(content.data(), content.size(), "LAMMPS");
        auto frame = file.read();
        CHECK(frame.size() == 3);
        CHECK(approx_eq(frame.positions()[0], Vector3D(0, 0, 0), 1e-12));
        CHECK(approx_eq(frame.positions()[1], Vector3D(2, 2, 2), 1e-12));
        CHECK(approx_eq(frame.positions()[2], Vector3D(4, 4, 4), 1e-12));
    }

    SECTION("Shuffled rows, in a different order at each step") {
        std::string content = id_snapshot(3, "id type x y z", "3 1 3 3 3\n1 1 1 1 1\n2 1 2 2 2\n") +
                              id_snapshot(
                                  3, "id type x y z", "2 1 22 22 22\n3 1 33 33 33\n1 1 11 11 11\n"
                              );
        auto file = Trajectory::memory_reader(content.data(), content.size(), "LAMMPS");
        auto frame = file.read();
        CHECK(approx_eq(frame.positions()[0], Vector3D(1, 1, 1), 1e-12));
        CHECK(approx_eq(frame.positions()[2], Vector3D(3, 3, 3), 1e-12));
        frame = file.read();
        CHECK(approx_eq(frame.positions()[0], Vector3D(11, 11, 11), 1e-12));
        CHECK(approx_eq(frame.positions()[1], Vector3D(22, 22, 22), 1e-12));
        CHECK(approx_eq(frame.positions()[2], Vector3D(33, 33, 33), 1e-12));
    }

    SECTION("Consecutive steps with the same ID sequence each give the right atom order") {
        // the second step has the same IDs in the same row order, and its own positions;
        // this checks the output of both frames, not how the order was obtained
        std::string content = id_snapshot(3, "id type x y z", "3 1 3 3 3\n1 1 1 1 1\n2 1 2 2 2\n") +
                              id_snapshot(
                                  3, "id type x y z", "3 1 33 33 33\n1 1 11 11 11\n2 1 22 22 22\n"
                              );
        auto file = Trajectory::memory_reader(content.data(), content.size(), "LAMMPS");
        auto frame = file.read();
        CHECK(approx_eq(frame.positions()[0], Vector3D(1, 1, 1), 1e-12));
        CHECK(approx_eq(frame.positions()[2], Vector3D(3, 3, 3), 1e-12));
        frame = file.read();
        CHECK(approx_eq(frame.positions()[0], Vector3D(11, 11, 11), 1e-12));
        CHECK(approx_eq(frame.positions()[1], Vector3D(22, 22, 22), 1e-12));
        CHECK(approx_eq(frame.positions()[2], Vector3D(33, 33, 33), 1e-12));
    }

    SECTION("The set of dumped atoms changes between steps (a threshold dump)") {
        std::string content = id_snapshot(3, "id type x y z", "1 1 1 1 1\n2 1 2 2 2\n3 1 3 3 3\n") +
                              id_snapshot(
                                  3, "id type x y z", "9 1 9 9 9\n2 1 22 22 22\n5 1 5 5 5\n"
                              );
        auto file = Trajectory::memory_reader(content.data(), content.size(), "LAMMPS");
        auto frame = file.read();
        CHECK(approx_eq(frame.positions()[2], Vector3D(3, 3, 3), 1e-12));
        frame = file.read();
        // the atoms of the second step are 2, 5 and 9, in that order
        CHECK(approx_eq(frame.positions()[0], Vector3D(22, 22, 22), 1e-12));
        CHECK(approx_eq(frame.positions()[1], Vector3D(5, 5, 5), 1e-12));
        CHECK(approx_eq(frame.positions()[2], Vector3D(9, 9, 9), 1e-12));
    }

    SECTION("A deleted atom leaves a gap, and a large ID takes the sorted path") {
        auto content = id_snapshot(3, "id type x y z", "4 1 4 4 4\n1 1 1 1 1\n2 1 2 2 2\n");
        auto file = Trajectory::memory_reader(content.data(), content.size(), "LAMMPS");
        auto frame = file.read();
        CHECK(approx_eq(frame.positions()[0], Vector3D(1, 1, 1), 1e-12));
        CHECK(approx_eq(frame.positions()[2], Vector3D(4, 4, 4), 1e-12));

        auto sparse = id_snapshot(3, "id type x y z", "1000000000 1 9 9 9\n5 1 5 5 5\n7 1 7 7 7\n");
        auto sparse_file = Trajectory::memory_reader(sparse.data(), sparse.size(), "LAMMPS");
        auto sparse_frame = sparse_file.read();
        CHECK(approx_eq(sparse_frame.positions()[0], Vector3D(5, 5, 5), 1e-12));
        CHECK(approx_eq(sparse_frame.positions()[1], Vector3D(7, 7, 7), 1e-12));
        CHECK(approx_eq(sparse_frame.positions()[2], Vector3D(9, 9, 9), 1e-12));
    }

    SECTION("Velocities, image flags and custom columns follow their atoms") {
        auto content = id_snapshot(
            2, "id type x y z vx vy vz ix iy iz foo",
            "7 1 7 7 7 0.7 0.7 0.7 0 0 1 70\n3 1 3 3 3 0.3 0.3 0.3 1 0 0 30\n"
        );
        auto file = Trajectory::memory_reader(content.data(), content.size(), "LAMMPS");
        auto frame = file.read();
        CHECK(approx_eq(frame.velocities()->at(0), Vector3D(0.3, 0.3, 0.3), 1e-12));
        CHECK(approx_eq(frame.velocities()->at(1), Vector3D(0.7, 0.7, 0.7), 1e-12));
        CHECK(frame[0].get("foo")->as_double() == 30.0);
        CHECK(frame[1].get("foo")->as_double() == 70.0);
        // the image of atom 3 moves it along x, in the periodic cell of 1000
        CHECK(approx_eq(frame.positions()[0], Vector3D(1003, 3, 3), 1e-9));
    }

    SECTION("Two shuffled frames of one length, with different sets and permutations") {
        // the second frame is not the first with new values: its IDs and its order differ
        std::string content = id_snapshot(3, "id type x y z", "9 1 9 9 9\n2 1 2 2 2\n5 1 5 5 5\n") +
                              id_snapshot(
                                  3, "id type x y z", "4 1 40 40 40\n7 1 70 70 70\n1 1 10 10 10\n"
                              );
        auto file = Trajectory::memory_reader(content.data(), content.size(), "LAMMPS");
        auto frame = file.read();
        CHECK(approx_eq(frame.positions()[0], Vector3D(2, 2, 2), 1e-12));
        CHECK(approx_eq(frame.positions()[1], Vector3D(5, 5, 5), 1e-12));
        CHECK(approx_eq(frame.positions()[2], Vector3D(9, 9, 9), 1e-12));
        frame = file.read();
        CHECK(approx_eq(frame.positions()[0], Vector3D(10, 10, 10), 1e-12));
        CHECK(approx_eq(frame.positions()[1], Vector3D(40, 40, 40), 1e-12));
        CHECK(approx_eq(frame.positions()[2], Vector3D(70, 70, 70), 1e-12));
    }

    SECTION("Ascending IDs with a gap after 1..k, and the largest 64-bit ID") {
        // 1, 2, 4 is ascending: no atom moves, the rank of 4 is 2
        auto ascending = id_snapshot(3, "id type x y z", "1 1 1 1 1\n2 1 2 2 2\n4 1 4 4 4\n");
        auto ascending_file =
            Trajectory::memory_reader(ascending.data(), ascending.size(), "LAMMPS");
        auto ascending_frame = ascending_file.read();
        CHECK(approx_eq(ascending_frame.positions()[2], Vector3D(4, 4, 4), 1e-12));

        // the largest 64-bit ID is ordered after the others, and is not a duplicate
        auto largest = id_snapshot(
            3, "id type x y z", "9223372036854775807 1 9 9 9\n5 1 5 5 5\n7 1 7 7 7\n"
        );
        auto largest_file = Trajectory::memory_reader(largest.data(), largest.size(), "LAMMPS");
        auto largest_frame = largest_file.read();
        CHECK(approx_eq(largest_frame.positions()[0], Vector3D(5, 5, 5), 1e-12));
        CHECK(approx_eq(largest_frame.positions()[1], Vector3D(7, 7, 7), 1e-12));
        CHECK(approx_eq(largest_frame.positions()[2], Vector3D(9, 9, 9), 1e-12));
    }

    SECTION("read_at in both directions over gapped IDs and an empty step") {
        // read_at is checked in both directions; the sequential read below starts
        // from a new trajectory. A read() right after read_at is not checked here:
        // Trajectory and the text format keep separate cursors, which another branch fixes.
        auto content = id_snapshot(3, "id type x y z", "9 1 9 9 9\n2 1 2 2 2\n5 1 5 5 5\n") +
                       id_snapshot(0, "id type x y z", "") +
                       id_snapshot(2, "id type x y z", "7 1 70 70 70\n1 1 10 10 10\n");
        auto file = Trajectory::memory_reader(content.data(), content.size(), "LAMMPS");
        auto frame = file.read_at(2);
        CHECK(frame.size() == 2);
        CHECK(approx_eq(frame.positions()[0], Vector3D(10, 10, 10), 1e-12));
        CHECK(approx_eq(frame.positions()[1], Vector3D(70, 70, 70), 1e-12));
        frame = file.read_at(0);
        CHECK(frame.size() == 3);
        CHECK(approx_eq(frame.positions()[0], Vector3D(2, 2, 2), 1e-12));
        CHECK(approx_eq(frame.positions()[1], Vector3D(5, 5, 5), 1e-12));
        CHECK(approx_eq(frame.positions()[2], Vector3D(9, 9, 9), 1e-12));
        frame = file.read_at(1);
        CHECK(frame.size() == 0);

        auto sequential = Trajectory::memory_reader(content.data(), content.size(), "LAMMPS");
        CHECK(sequential.read().size() == 3);
        CHECK(sequential.read().size() == 0);
        frame = sequential.read();
        CHECK(approx_eq(frame.positions()[0], Vector3D(10, 10, 10), 1e-12));
        CHECK(approx_eq(frame.positions()[1], Vector3D(70, 70, 70), 1e-12));
    }

    SECTION("Without an ID column the file order is kept") {
        auto content = id_snapshot(3, "type x y z", "1 3 3 3\n1 1 1 1\n1 2 2 2\n");
        auto file = Trajectory::memory_reader(content.data(), content.size(), "LAMMPS");
        auto frame = file.read();
        CHECK(approx_eq(frame.positions()[0], Vector3D(3, 3, 3), 1e-12));
        CHECK(approx_eq(frame.positions()[1], Vector3D(1, 1, 1), 1e-12));
        CHECK(approx_eq(frame.positions()[2], Vector3D(2, 2, 2), 1e-12));
    }

    SECTION("Shuffled IDs keep distinct per-atom properties with their atoms") {
        auto content = id_snapshot(
            2, "id type x y z fx fy fz", "7 1 7 7 7 71 72 73\n3 1 3 3 3 31 32 33\n"
        );
        auto file = Trajectory::memory_reader(content.data(), content.size(), "LAMMPS");
        auto frame = file.read();
        CHECK(frame[0].get("fx")->as_double() == 31.0);
        CHECK(frame[0].get("fy")->as_double() == 32.0);
        CHECK(frame[0].get("fz")->as_double() == 33.0);
        CHECK(frame[1].get("fx")->as_double() == 71.0);
        CHECK(frame[1].get("fy")->as_double() == 72.0);
        CHECK(frame[1].get("fz")->as_double() == 73.0);
    }

    SECTION("Image flags unwrap wrapped and scaled coordinates, not unwrapped ones") {
        // the rows are IDs [7, 3] in a 1000 cubic cell. Atom 7 is at x = 500 in the box with
        // an image flag of 1 along x. The reader converts scaled coordinates to Cartesian
        // and applies image offsets only to wrapped coordinates: x = 500 and xs = 0.5 both
        // give 1500, while xu = 1500 and xsu = 1.5 (already unwrapped) stay 1500.
        // Atom 7 is the second atom in ID order.
        auto atom_7 = [](const char* coords, const char* values) {
            std::string columns = std::string("id type ") + coords + " ix iy iz";
            std::string rows = std::string("7 1 ") + values + " 1 0 0\n3 1 0 0 0 0 0 0\n";
            auto content = id_snapshot(2, columns, rows);
            auto file = Trajectory::memory_reader(content.data(), content.size(), "LAMMPS");
            return file.read().positions()[1];
        };
        CHECK(approx_eq(atom_7("x y z", "500 0 0"), Vector3D(1500, 0, 0), 1e-9));
        CHECK(approx_eq(atom_7("xs ys zs", "0.5 0 0"), Vector3D(1500, 0, 0), 1e-9));
        CHECK(approx_eq(atom_7("xu yu zu", "1500 0 0"), Vector3D(1500, 0, 0), 1e-9));
        CHECK(approx_eq(atom_7("xsu ysu zsu", "1.5 0 0"), Vector3D(1500, 0, 0), 1e-9));
    }

    SECTION("IDs with a tab, a sign, leading zeros or the largest 64-bit value are read") {
        // a tab before the ID stays in the field, since rows are split on spaces only
        auto tab = id_snapshot(2, "id type x y z", "\t+0002 1 2 2 2\n1 1 1 1 1\n");
        auto tab_file = Trajectory::memory_reader(tab.data(), tab.size(), "LAMMPS");
        auto tab_frame = tab_file.read();
        CHECK(approx_eq(tab_frame.positions()[0], Vector3D(1, 1, 1), 1e-12));
        CHECK(approx_eq(tab_frame.positions()[1], Vector3D(2, 2, 2), 1e-12));

        // a sign, leading zeros and the upper limit of a 64-bit ID together, shuffled
        auto largest = id_snapshot(
            2, "id type x y z", "+0009223372036854775807 1 9 9 9\n5 1 5 5 5\n"
        );
        auto largest_file = Trajectory::memory_reader(largest.data(), largest.size(), "LAMMPS");
        auto largest_frame = largest_file.read();
        CHECK(approx_eq(largest_frame.positions()[0], Vector3D(5, 5, 5), 1e-12));
        CHECK(approx_eq(largest_frame.positions()[1], Vector3D(9, 9, 9), 1e-12));
    }

    SECTION("Duplicate, zero, negative and malformed IDs are format errors") {
        // each case checks the exception type and the message
        // reads a snapshot and checks that it raises a FormatError with this message
        auto check = [](const std::string& content, const std::string& message) {
            CHECK_THROWS_AS(
                Trajectory::memory_reader(content.data(), content.size(), "LAMMPS").read(),
                FormatError
            );
            CHECK_THROWS_WITH(
                Trajectory::memory_reader(content.data(), content.size(), "LAMMPS").read(),
                message
            );
        };

        // a duplicate among small IDs, which are indexed by a table
        check(
            id_snapshot(3, "id type x y z", "9 1 0 0 0\n2 1 0 0 0\n9 1 0 0 0\n"),
            "found atoms with the same ID in LAMMPS format: 9 is already present"
        );
        // a duplicate among large IDs, which are sorted rather than indexed
        check(
            id_snapshot(3, "id type x y z", "1000000000 1 0 0 0\n5 1 0 0 0\n1000000000 1 0 0 0\n"),
            "found atoms with the same ID in LAMMPS format: 1000000000 is already present"
        );
        check(
            id_snapshot(2, "id type x y z", "0 1 0 0 0\n2 1 0 0 0\n"),
            "LAMMPS atom IDs must be positive, got 0"
        );
        check(
            id_snapshot(2, "id type x y z", "-1 1 0 0 0\n2 1 0 0 0\n"),
            "LAMMPS atom IDs must be positive, got -1"
        );

        // tokens that are not integers, that have no digit, or that do not fit in
        // 64 bits name the token; a bare sign must not read as zero
        for (const auto* token :
             {"1.5", "abc", "+", "-", "9223372036854775808", "-9223372036854775809"}) {
            check(
                id_snapshot(2, "id type x y z", std::string(token) + " 1 0 0 0\n2 1 0 0 0\n"),
                "expected a signed 64-bit integer as LAMMPS atom ID, got '" + std::string(token) +
                    "'"
            );
        }
    }
}

TEST_CASE("Write files in LAMMPS Atom format") {
    SECTION("Single frame") {
        auto tmpfile = NamedTempPath(".lammpstrj");
        const auto* EXPECTED_CONTENT = "ITEM: UNITS\n"
                                      "real\n"
                                      "ITEM: TIMESTEP\n"
                                      "0\n"
                                      "ITEM: NUMBER OF ATOMS\n"
                                      "2\n"
                                      "ITEM: BOX BOUNDS pp pp pp\n"
                                      "0.000000000000e+00 0.000000000000e+00\n"
                                      "0.000000000000e+00 0.000000000000e+00\n"
                                      "0.000000000000e+00 0.000000000000e+00\n"
                                      "ITEM: ATOMS id xu yu zu type element mass q\n"
                                      "1 1 2 3 1 A 0 0\n"
                                      "2 1 2 3 2 B 10.81 0\n";

        auto frame = Frame(UnitCell());
        frame.add_atom(Atom("A"), {1, 2, 3});
        frame.add_atom(Atom("B"), {1, 2, 3});
        auto file = Trajectory(tmpfile, 'w');
        file.write(frame);
        file.close();

        auto check_traj = Trajectory(tmpfile);
        CHECK(check_traj.size() == 1);
        frame = check_traj.read();
        CHECK(frame.size() == 2);
        CHECK(approx_eq(frame.positions()[1], Vector3D(1.0, 2.0, 3.0), 1e-3));
        CHECK(frame[0].type() == "1"); // generated type should start at 1
        CHECK(frame[1].type() == "2");
        CHECK(frame.cell().shape() == UnitCell::INFINITE);
        check_traj.close();

        auto content = read_text_file(tmpfile);
        CHECK(content == EXPECTED_CONTENT);
    }

    SECTION("Multiple frames") {
        auto tmpfile = NamedTempPath(".lammpstrj");
        const auto* EXPECTED_CONTENT =
            "ITEM: UNITS\n"
            "real\n"
            "ITEM: TIMESTEP\n"
            "0\n"
            "ITEM: NUMBER OF ATOMS\n"
            "4\n"
            "ITEM: BOX BOUNDS pp pp pp\n"
            "0.000000000000e+00 2.200000000000e+01\n"
            "0.000000000000e+00 2.200000000000e+01\n"
            "0.000000000000e+00 2.200000000000e+01\n"
            "ITEM: ATOMS id xu yu zu type element mass q\n"
            "1 1 2 3 1 A 0 0\n"
            "2 1 2 3 2 B 10.81 0\n"
            "3 1 2 3 10 C 12.011 0\n"
            "4 1 2 3 11 D 0 0\n"
            "ITEM: UNITS\n"
            "cgs\n"
            "ITEM: TIME\n"
            "235.67\n"
            "ITEM: TIMESTEP\n"
            "0\n"
            "ITEM: NUMBER OF ATOMS\n"
            "7\n"
            "ITEM: BOX BOUNDS xy xz yz pp pp pp\n"
            "0.000000000000e+00 2.200000000000e+01 -1.100000000000e+01\n"
            "0.000000000000e+00 1.905255888326e+01 -2.200000000000e+01\n"
            "0.000000000000e+00 3.020991811064e+01 2.322414363865e+01\n"
            "ITEM: ATOMS id xu yu zu type element mass q vx vy vz\n"
            "1 1 2 3 1 A 0 -1 0 0 0\n"
            "2 1 2 3 2 B 10.81 2.5 0 0 0\n"
            "3 1 2 3 12 C 12.011 0 0 0 0\n"
            "4 1 2 3 11 D 0 0 0 0 0\n"
            "5 4 5 6 13 E 0 0 9 10 11\n"
            "6 4 5 6 14 F 18.9984 0 9 10 11\n"
            "7 4 5 6 15 G 0 0 9 10 11\n";

        auto frame = Frame(UnitCell({22, 22, 22}));
        frame.add_atom(Atom("A"), {1, 2, 3});
        frame.add_atom(Atom("B"), {1, 2, 3});
        frame.add_atom(Atom("C"), {1, 2, 3});
        frame.add_atom(Atom("D"), {1, 2, 3});
        // set the first types to valid LAMMPS types
        frame[0].set_type("1");
        frame[1].set_type("2");
        frame[2].set_type("10");

        auto file = Trajectory(tmpfile, 'w');
        file.write(frame);

        frame[2].set_type(""); // empty type

        frame.set("lammps_units", "cgs");
        frame.set("time", 235.67);
        frame.set_cell(UnitCell({22, 22, 44}, {45, 120, 120}));
        frame.add_velocities();

        frame.add_atom(Atom("E"), {4, 5, 6}, {9, 10, 11});
        frame.add_atom(Atom("F"), {4, 5, 6}, {9, 10, 11});
        frame.add_atom(Atom("G"), {4, 5, 6}, {9, 10, 11});

        frame[0].set_charge(-1.0);
        frame[1].set_charge(2.5);

        file.write(frame);
        file.close();

        auto check_traj = Trajectory(tmpfile);
        CHECK(check_traj.size() == 2);
        CHECK(check_traj.read().size() == 4);
        frame = check_traj.read();
        CHECK(frame.size() == 7);
        CHECK(approx_eq(frame.positions()[0], Vector3D(1.0, 2.0, 3.0), 1e-3));
        CHECK(frame.cell().shape() == UnitCell::TRICLINIC);
        CHECK(approx_eq(frame.cell().lengths(), Vector3D(22.0, 22.0, 44.0), 1e-2));
        CHECK(approx_eq(frame.cell().angles(), Vector3D(45.0, 120.0, 120.0), 1e-2));
        check_traj.close();

        auto content = read_text_file(tmpfile);
        CHECK(content == EXPECTED_CONTENT);
    }
}

TEST_CASE("Read files in memory") {
    SECTION("Reading from memory") {
        std::string content(R"(ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
2
ITEM: BOX BOUNDS pp pp pp
0.0000000000000000e+00 2.0000000000000000e+01
0.0000000000000000e+00 3.0000000000000000e+01
0.0000000000000000e+00 4.0000000000000000e+01
ITEM: ATOMS id type x y z
1 1 5 5 5
2 5 6.5 6.5 6.5
)");

        auto file = Trajectory::memory_reader(content.data(), content.size(), "LAMMPS");
        CHECK(file.size() == 1);

        auto frame = file.read();
        CHECK(frame.size() == 2);
        CHECK(frame.cell().shape() == UnitCell::ORTHORHOMBIC);
        CHECK(approx_eq(frame.cell().lengths(), Vector3D(20.0, 30.0, 40.0), 1e-2));
        CHECK(approx_eq(frame.cell().angles(), Vector3D(90.0, 90.0, 90.0), 1e-2));
        auto positions = frame.positions();
        CHECK(approx_eq(positions[0], Vector3D(5.0, 5.0, 5.0), 1e-2));
        CHECK(approx_eq(positions[1], Vector3D(6.5, 6.5, 6.5), 1e-2));
        CHECK(frame[0].type() == "1");
        CHECK(frame[0].name() == "");
        CHECK(frame[1].type() == "5");
    }

    SECTION("Frame properties") {
        std::string content(R"(ITEM: UNITS
lj
ITEM: TIME
250.5
ITEM: TIMESTEP
5
ITEM: NUMBER OF ATOMS
0
ITEM: BOX BOUNDS pp pp pp
0.0000000000000000e+00 1.0000000000000000e+01
0.0000000000000000e+00 1.0000000000000000e+01
0.0000000000000000e+00 1.0000000000000000e+01
ITEM: ATOMS id type x y z
ITEM: UNITS
metal
ITEM: TIMESTEP
15
ITEM: NUMBER OF ATOMS
3
ITEM: BOX BOUNDS pp pp pp
0.0000000000000000e+00 1.0000000000000000e+01
0.0000000000000000e+00 1.0000000000000000e+01
0.0000000000000000e+00 1.0000000000000000e+01
ITEM: ATOMS id type x y z
1 1 5 5 5
2 1 5 5 5
3 1 5 5 5
ITEM: TIME
335.678
ITEM: TIMESTEP
20
ITEM: NUMBER OF ATOMS
0
ITEM: BOX BOUNDS pp pp pp
0.0000000000000000e+00 1.0000000000000000e+01
0.0000000000000000e+00 1.0000000000000000e+01
0.0000000000000000e+00 1.0000000000000000e+01
ITEM: ATOMS id type x y z
)");

        auto file = Trajectory::memory_reader(content.data(), content.size(), "LAMMPS");
        CHECK(file.size() == 3);

        auto frame = file.read();
        CHECK(frame.size() == 0);
        CHECK(*frame.get("lammps_units") == "lj");
        CHECK(approx_eq((*frame.get("time")).as_double(), 250.5, 1e-6));
        CHECK(frame.index() == 0);
        CHECK(frame.get("simulation_step")->as_double() == 5);

        frame = file.read();
        CHECK(frame.size() == 3);
        CHECK(*frame.get("lammps_units") == "metal");
        CHECK(!frame.get("time"));
        CHECK(frame.index() == 1);
        CHECK(frame.get("simulation_step")->as_double() == 15);

        frame = file.read();
        CHECK(frame.size() == 0);
        CHECK(!frame.get("lammps_units"));
        CHECK(approx_eq((*frame.get("time")).as_double(), 335.678, 1e-6));
        CHECK(frame.index() == 2);
        CHECK(frame.get("simulation_step")->as_double() == 20);
    }

    SECTION("Atom properties") {
        std::string content(R"(ITEM: TIMESTEP
7
ITEM: NUMBER OF ATOMS
2
ITEM: BOX BOUNDS pp pp pp
-1.5000000000000000e+00 2.0000000000000000e+01
-2.6000000000000000e+00 3.0000000000000000e+01
-3.7000000000000000e+00 4.0000000000000000e+01
ITEM: ATOMS type element z mass y x vy vz q id
32 Ge -1.234 72.6 50.432 1.555 -2.345 6.456 2.5 2
87 Fr 7 223.0 6 5 8 9 -1 1
)"); // column order very messed up

        auto file = Trajectory::memory_reader(content.data(), content.size(), "LAMMPS");
        CHECK(file.size() == 1);

        auto frame = file.read();
        CHECK(frame.size() == 2);
        CHECK(approx_eq(frame.cell().lengths(), Vector3D(21.5, 32.6, 43.7), 1e-2));
        CHECK(approx_eq(frame.cell().angles(), Vector3D(90.0, 90.0, 90.0), 1e-2));
        auto positions = frame.positions();
        CHECK(approx_eq(positions[0], Vector3D(5.0, 6.0, 7.0), 1e-2));
        CHECK(approx_eq(positions[1], Vector3D(1.555, 50.432, -1.234), 1e-2));
        auto velocities = *frame.velocities();
        CHECK(approx_eq(velocities[0], Vector3D(0.0, 8.0, 9.0), 1e-6));
        CHECK(approx_eq(velocities[1], Vector3D(0.0, -2.345, 6.456), 1e-6));
        CHECK(frame.index() == 0);
        CHECK(frame.get("simulation_step")->as_double() == 7);
        CHECK(frame[0].type() == "87");
        CHECK(frame[1].type() == "32");
        CHECK(frame[0].name() == "Fr");
        CHECK(frame[1].name() == "Ge");
        CHECK(approx_eq(frame[0].mass(), 223.0, 1e-6));
        CHECK(approx_eq(frame[1].mass(), 72.6, 1e-6));
        CHECK(approx_eq(frame[0].charge(), -1, 1e-6));
        CHECK(approx_eq(frame[1].charge(), 2.5, 1e-6));
    }

    SECTION("Best position representation") {
        std::string content(R"(ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp
0.0000000000000000e+00 2.0000000000000000e+01
0.0000000000000000e+00 3.0000000000000000e+01
0.0000000000000000e+00 4.0000000000000000e+01
ITEM: ATOMS id type y z xs ys zs
1 1 -1 -1 0.5 0.5 0.5
ITEM: TIMESTEP
1
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp
0.0000000000000000e+00 2.0000000000000000e+01
0.0000000000000000e+00 3.0000000000000000e+01
0.0000000000000000e+00 4.0000000000000000e+01
ITEM: ATOMS id type x y z xu yu zu xus yus zus
1 1 -1 -1 -1 150.5 160.6 170.7 -1 -1 -1
ITEM: TIMESTEP
2
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp
0.0000000000000000e+00 2.0000000000000000e+01
0.0000000000000000e+00 3.0000000000000000e+01
0.0000000000000000e+00 4.0000000000000000e+01
ITEM: ATOMS id type
1 1
)");

        auto file = Trajectory::memory_reader(content.data(), content.size(), "LAMMPS");
        CHECK(file.size() == 3);

        auto frame = file.read();
        CHECK(frame.size() == 1);
        auto positions = frame.positions();
        CHECK(approx_eq(positions[0], Vector3D(10.0, 15.0, 20.0), 1e-2));

        frame = file.read();
        CHECK(frame.size() == 1);
        positions = frame.positions();
        CHECK(approx_eq(positions[0], Vector3D(150.5, 160.6, 170.7), 1e-2));

        frame = file.read();
        CHECK(frame.size() == 1);
        positions = frame.positions();
        CHECK(approx_eq(positions[0], Vector3D(0.0, 0.0, 0.0), 1e-2));
    }

    SECTION("Triclinic boxes") {
        std::string content(R"(ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS pp pp pp xy xz yz
-4.0000000000000000e+00 6.0000000000000000e+00 5.0000000000000000e+00
0.0000000000000000e+00 2.0000000000000000e+01 4.0000000000000000e+00
-1.0000000000000000e+00 1.0000000000000000e+01 3.5000000000000000e+00
ITEM: ATOMS id type x y z
1 1 5 5 5
ITEM: TIMESTEP
1
ITEM: NUMBER OF ATOMS
1
ITEM: BOX BOUNDS xy xz yz pp pp pp
-4.0000000000000000e+00 6.0000000000000000e+00 5.0000000000000000e+00
0.0000000000000000e+00 2.0000000000000000e+01 4.0000000000000000e+00
-1.0000000000000000e+00 1.0000000000000000e+01 3.5000000000000000e+00
ITEM: ATOMS id type xs ys zs ix iy iz
1 1 0.604545 0.154545 0.545455 3 1 1
)"); // in older LAMMPS versions (pre Apr 2011 [f7ce527]) the boundary flags come before 'xy xz yz'

        auto file = Trajectory::memory_reader(content.data(), content.size(), "LAMMPS");
        CHECK(file.size() == 2);

        auto frame = file.read();
        CHECK(frame.size() == 1);
        CHECK(frame.cell().shape() == UnitCell::TRICLINIC);
        CHECK(approx_eq(frame.cell().lengths(), Vector3D(10.0, 20.616, 12.217), 1e-3));
        CHECK(approx_eq(frame.cell().angles(), Vector3D(69.063, 70.888, 75.964), 1e-3));
        auto positions = frame.positions();
        CHECK(approx_eq(positions[0], Vector3D(5.0, 5.0, 5.0), 1e-2));

        frame = file.read();
        CHECK(frame.size() == 1);
        CHECK(frame.cell().shape() == UnitCell::TRICLINIC);
        CHECK(approx_eq(frame.cell().lengths(), Vector3D(10.0, 20.616, 12.217), 1e-3));
        CHECK(approx_eq(frame.cell().angles(), Vector3D(69.063, 70.888, 75.964), 1e-3));
        positions = frame.positions();
        CHECK(approx_eq(positions[0], Vector3D(44.0, 28.5, 16.0), 1e-3));
    }
}
