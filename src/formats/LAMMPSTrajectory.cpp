// Chemfiles, a modern library for chemistry file reading and writing
// Copyright (C) Guillaume Fraux and contributors -- BSD license

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <utility>

#include <array>
#include <string>
#include <vector>
#include <string_view>

#include "chemfiles/Property.hpp"
#include "chemfiles/error_fmt.hpp"
#include "chemfiles/external/optional.hpp"
#include "chemfiles/parse.hpp"
#include "chemfiles/types.hpp"
#include "chemfiles/unreachable.hpp"
#include "chemfiles/utils.hpp"
#include "chemfiles/warnings.hpp"

#include "chemfiles/File.hpp"
#include "chemfiles/FormatMetadata.hpp"
#include "chemfiles/Frame.hpp"
#include "chemfiles/UnitCell.hpp"

#include "chemfiles/formats/LAMMPSTrajectory.hpp"

using namespace chemfiles;

template <> const FormatMetadata& chemfiles::format_metadata<LAMMPSTrajectoryFormat>() {
    static FormatMetadata metadata;
    metadata.name = "LAMMPS";
    metadata.extension = ".lammpstrj";
    metadata.description = "LAMMPS text trajectory format";
    metadata.reference = "https://lammps.sandia.gov/doc/dump.html";

    metadata.read = true;
    metadata.write = true;
    metadata.memory = true;

    metadata.positions = true;
    metadata.velocities = true;
    metadata.unit_cell = true;
    metadata.atoms = true;
    metadata.bonds = false;
    metadata.residues = false;
    return metadata;
}

using chemfiles::details::is_lower_triangular;

static optional<std::string_view> get_item(std::string_view line) {
    auto splitted = split(line, ':');
    if (splitted.size() != 2 || trim(splitted[0]) != "ITEM") {
        return nullopt;
    }
    return trim(splitted[1]);
}

// The rows of a step in the order of their atom IDs, which is the order of the atoms in the frame.
// A dense table of 4 * (largest ID + 1) bytes indexed by ID is used while the largest ID is at
// most 2N + 16, and a sort of the row indices otherwise. Duplicate IDs are a format error.
// Rows are kept as 32-bit indices, so a step that is not in ascending ID order can have at most
// 4,294,967,295 atoms; the largest 32-bit value is the "no row" marker.
static std::vector<uint32_t> rows_by_id(const std::vector<int64_t>& ids) {
    const size_t natoms = ids.size();
    const auto none = std::numeric_limits<uint32_t>::max();
    if (natoms > none) {
        throw format_error("too many atoms in a LAMMPS step to order them by ID: {}", natoms);
    }
    std::vector<uint32_t> order;
    if (natoms == 0) {
        return order;
    }
    order.reserve(natoms);
    const auto largest = *std::max_element(ids.begin(), ids.end());
    auto duplicate = [](int64_t id) {
        return format_error(
            "found atoms with the same ID in LAMMPS format: {} is already present", id
        );
    };
    if (largest <= static_cast<int64_t>(2 * natoms + 16)) {
        std::vector<uint32_t> row_of_id(static_cast<size_t>(largest) + 1, none);
        for (size_t row = 0; row < natoms; ++row) {
            auto& slot = row_of_id[static_cast<size_t>(ids[row])];
            if (slot != none) {
                throw duplicate(ids[row]);
            }
            slot = static_cast<uint32_t>(row);
        }
        for (const auto row : row_of_id) {
            if (row != none) {
                order.push_back(row);
            }
        }
    } else {
        order.resize(natoms);
        std::iota(order.begin(), order.end(), uint32_t(0));
        std::sort(order.begin(), order.end(), [&ids](uint32_t a, uint32_t b) {
            return ids[a] < ids[b];
        });
        for (size_t rank = 1; rank < natoms; ++rank) {
            if (ids[order[rank]] == ids[order[rank - 1]]) {
                throw duplicate(ids[order[rank]]);
            }
        }
    }
    return order;
}

// An atom ID is a signed 64-bit integer; any other token in the ID column is a format error.
// parse<int64_t> reads a bare sign as zero, so the token must also start with a digit.
static int64_t parse_atom_id(std::string_view token) {
    auto malformed = [token]() {
        return format_error("expected a signed 64-bit integer as LAMMPS atom ID, got '{}'", token);
    };
    // parse<int64_t> skips whitespace around the number, so the digit check does too
    const auto trimmed = trim(token);
    const auto digits = (!trimmed.empty() && (trimmed[0] == '+' || trimmed[0] == '-'))
                            ? trimmed.substr(1)
                            : trimmed;
    if (digits.empty() || !is_ascii_digit(digits[0])) {
        throw malformed();
    }
    try {
        return parse<int64_t>(token);
    } catch (const Error&) {
        throw malformed();
    }
}

std::array<double, 3> LAMMPSTrajectoryFormat::read_cell(Frame& frame) {
    auto line = file_.readline();
    auto item = get_item(line);
    try {
        if (!item) {
            throw format_error("expected an ITEM entry in LAMMPS format, got '{}'", line);
        }
        auto splitted = split(*item, ' ');
        if (splitted[0] == "BOX" && splitted[1] == "BOUNDS") {
            auto matrix = Matrix3D::unit();
            std::array<double, 3> origin;
            auto shape = UnitCell::ORTHORHOMBIC;
            if (splitted.size() >= 5 && (*item).find("xy xz yz") != std::string_view::npos) {
                shape = UnitCell::TRICLINIC;
            }
            line = file_.readline();
            splitted = split(line, ' ');
            if ((shape == UnitCell::ORTHORHOMBIC && splitted.size() != 2) ||
                (shape == UnitCell::TRICLINIC && splitted.size() != 3)) {
                size_t expected_dims = (shape == UnitCell::ORTHORHOMBIC) ? 2 : 3;
                throw format_error(
                    "incomplete box dimensions in LAMMPS format, expected {} but got {}",
                    expected_dims, splitted.size());
            }
            double xlo = parse<double>(splitted[0]);
            double xhi = parse<double>(splitted[1]);
            matrix[0][0] = xhi - xlo;
            origin[0] = xlo;
            if (shape == UnitCell::TRICLINIC) {
                matrix[1][0] = parse<double>(splitted[2]);
            }

            line = file_.readline();
            splitted = split(line, ' ');
            if ((shape == UnitCell::ORTHORHOMBIC && splitted.size() != 2) ||
                (shape == UnitCell::TRICLINIC && splitted.size() != 3)) {
                size_t expected_dims = (shape == UnitCell::ORTHORHOMBIC) ? 2 : 3;
                throw format_error(
                    "incomplete box dimensions in LAMMPS format, expected {} but got {}",
                    expected_dims, splitted.size());
            }
            double ylo = parse<double>(splitted[0]);
            double yhi = parse<double>(splitted[1]);
            matrix[1][1] = yhi - ylo;
            origin[1] = ylo;
            if (shape == UnitCell::TRICLINIC) {
                matrix[2][0] = parse<double>(splitted[2]);
            }

            line = file_.readline();
            splitted = split(line, ' ');
            if ((shape == UnitCell::ORTHORHOMBIC && splitted.size() != 2) ||
                (shape == UnitCell::TRICLINIC && splitted.size() != 3)) {
                size_t expected_dims = (shape == UnitCell::ORTHORHOMBIC) ? 2 : 3;
                throw format_error(
                    "incomplete box dimensions in LAMMPS format, expected {} but got {}",
                    expected_dims, splitted.size());
            }
            double zlo = parse<double>(splitted[0]);
            double zhi = parse<double>(splitted[1]);
            matrix[2][2] = zhi - zlo;
            origin[2] = zlo;
            if (shape == UnitCell::TRICLINIC) {
                matrix[2][1] = parse<double>(splitted[2]);
            }

            auto cell = UnitCell(matrix);
            frame.set_cell(cell);
            return origin;
        } else {
            throw format_error("missing 'BOX BOUNDS' item in LAMMPS format");
        }
    } catch (const Error& e) {
        throw format_error("can not read box header in LAMMPS format: {}", e.what());
    }
}

/// LAMMPS is able to dump various per-atom properties and arbitrary user-defined
/// variables
enum lammps_atom_attr_t: std::uint8_t {
    // other possible attributes that are not important for chemfiles
    CUSTOM,
    // atom ID
    ATOMID,
    // atom type
    TYPE,
    // name of atom element
    ELEMENT,
    // atom mass
    MASS,
    // unscaled atom coordinates
    POSX,
    POSY,
    POSZ,
    // scaled atom coordinates
    POSXS,
    POSYS,
    POSZS,
    // unwrapped atom coordinates
    POSXU,
    POSYU,
    POSZU,
    // scaled unwrapped atom coordinates
    POSXSU,
    POSYSU,
    POSZSU,
    // box image that the atom is in
    IMGX,
    IMGY,
    IMGZ,
    // atom velocities
    VELX,
    VELY,
    VELZ,
    // atom charge
    CHARGE,
};

// LAMMPS is able to dump the atomic positions in multiple formats
// multiple of these representations might be present simultaneously in a frame
// possible representations of the atomic positions
enum lammps_position_representation_t: std::uint8_t {
    // no atomic positions in frame
    NOPOS,
    // wrapped positions as x,y,z
    WRAPPED,
    // scaled positions as xs,ys,zs
    SCALED,
    // unwrapped positions as xu,yu,zu
    UNWRAPPED,
    // scaled unwrapped positions as xsu,ysu,zsu
    SCALED_UNWRAPPED,
};

static lammps_atom_attr_t attribute_from_str(std::string_view attr_str) {
    if (attr_str == "id") {
        return ATOMID;
    } else if (attr_str == "type") {
        return TYPE;
    } else if (attr_str == "element") {
        return ELEMENT;
    } else if (attr_str == "mass") {
        return MASS;
    } else if (attr_str == "x") {
        return POSX;
    } else if (attr_str == "y") {
        return POSY;
    } else if (attr_str == "z") {
        return POSZ;
    } else if (attr_str == "xs") {
        return POSXS;
    } else if (attr_str == "ys") {
        return POSYS;
    } else if (attr_str == "zs") {
        return POSZS;
    } else if (attr_str == "xu") {
        return POSXU;
    } else if (attr_str == "yu") {
        return POSYU;
    } else if (attr_str == "zu") {
        return POSZU;
    } else if (attr_str == "xsu") {
        return POSXSU;
    } else if (attr_str == "ysu") {
        return POSYSU;
    } else if (attr_str == "zsu") {
        return POSZSU;
    } else if (attr_str == "ix") {
        return IMGX;
    } else if (attr_str == "iy") {
        return IMGY;
    } else if (attr_str == "iz") {
        return IMGZ;
    } else if (attr_str == "vx") {
        return VELX;
    } else if (attr_str == "vy") {
        return VELY;
    } else if (attr_str == "vz") {
        return VELZ;
    } else if (attr_str == "q") {
        return CHARGE;
    } else {
        return CUSTOM;
    }
}

struct AtomField {
    std::string name;
    lammps_atom_attr_t kind;
};

static lammps_position_representation_t
detect_best_pos_representation(const std::vector<AtomField>& fields) {
    int wrapped_count = 0;
    int scaled_count = 0;
    int unwrapped_count = 0;
    int scaled_unwrapped_count = 0;
    for (const auto& atom_field : fields) {
        switch (atom_field.kind) {
        case POSX:
        case POSY:
        case POSZ:
            ++wrapped_count;
            break;
        case POSXS:
        case POSYS:
        case POSZS:
            ++scaled_count;
            break;
        case POSXU:
        case POSYU:
        case POSZU:
            ++unwrapped_count;
            break;
        case POSXSU:
        case POSYSU:
        case POSZSU:
            ++scaled_unwrapped_count;
            break;
        default:
            break;
        }
    }
    // choose the coordinate style that is defined for the most dimensions
    // prefer unwrapped coordinates over wrapped coordinates
    // and prefer non-scaled coordinates over scaled coordinates
    if (wrapped_count == 0 && scaled_count == 0 && unwrapped_count == 0 &&
        scaled_unwrapped_count == 0) {
        // no positions defined
        return NOPOS;
    } else if (unwrapped_count >= scaled_unwrapped_count && unwrapped_count >= wrapped_count &&
               unwrapped_count >= scaled_count) {
        return UNWRAPPED;
    } else if (scaled_unwrapped_count >= wrapped_count && scaled_unwrapped_count >= scaled_count) {
        return SCALED_UNWRAPPED;
    } else if (wrapped_count >= scaled_count) {
        return WRAPPED;
    } else {
        return SCALED;
    }
}

static void unwrap(Vector3D& position, std::array<int, 3>& image, Matrix3D& matrix) {
    // unwrap coordinates by using image data
    position[0] += image[0] * matrix[0][0] + image[1] * matrix[1][0] + image[2] * matrix[2][0];
    position[1] += image[1] * matrix[1][1] + image[2] * matrix[2][1];
    position[2] += image[2] * matrix[2][2];
}

void LAMMPSTrajectoryFormat::read_next(Frame& frame) {
    auto item = get_item(file_.readline());
    if (!item) {
        throw format_error("can not read next step as LAMMPS format: expected an ITEM entry");
    }
    if (*item == "UNITS") { // optional
        frame.set("lammps_units", std::string(trim(file_.readline())));
        item = get_item(file_.readline());
        if (!item) {
            throw format_error("can not read next step as LAMMPS format: expected an ITEM entry");
        }
    }
    if (*item == "TIME") { // optional
        double time = parse<double>(trim(file_.readline()));
        frame.set("time", time);
        item = get_item(file_.readline());
        if (!item) {
            throw format_error("can not read next step as LAMMPS format: expected an ITEM entry");
        }
    }

    if (*item == "TIMESTEP") {
        int64_t timestep = parse<int64_t>(trim(file_.readline()));
        frame.set("simulation_step", timestep);
    } else {
        throw format_error("can not read next step as LAMMPS format: expected 'TIMESTEP' got '{}'",
                           *item);
    }

    size_t natoms = 0;
    item = get_item(file_.readline());
    if (item && *item == "NUMBER OF ATOMS") {
        int64_t lmp_natoms = parse<int64_t>(trim(file_.readline()));
        natoms = static_cast<size_t>(lmp_natoms);
    } else {
        throw format_error("can not read next step as LAMMPS format: expected "
                           "'NUMBER OF ATOMS' got '{}'",
                           *item);
    }

    // LAMMPS can have boxes that do not use (0,0,0) as origin
    auto origin = read_cell(frame);

    item = get_item(file_.readline());
    if (!item) {
        throw format_error("can not read next step as LAMMPS format: expected an ITEM entry");
    }
    auto atoms_item = split(*item, ' ');
    if (atoms_item.empty() || atoms_item[0] != "ATOMS") {
        throw format_error("can not read next step as LAMMPS format: expected 'ATOMS' got '{}'",
                           *item);
    }
    std::vector<AtomField> fields;
    fields.reserve(atoms_item.size() - 1);
    optional<size_t> atomid_column = nullopt;
    optional<std::vector<std::array<int, 3>>> images = nullopt;
    for (size_t i = 1; i < atoms_item.size(); ++i) {
        auto attr = attribute_from_str(atoms_item[i]);
        if (attr == ATOMID) {
            atomid_column = i - 1;
        }
        if (attr == VELX || attr == VELY || attr == VELZ) {
            frame.add_velocities();
        }
        if (attr == IMGX || attr == IMGY || attr == IMGZ) {
            images = std::vector<std::array<int, 3>>(natoms, {0, 0, 0});
        }
        fields.push_back({std::string(atoms_item[i]), attr});
    }
    lammps_position_representation_t use_pos_repr = detect_best_pos_representation(fields);

    frame.resize(natoms);
    auto positions = frame.positions();
    auto velocities = frame.velocities();

    // The atoms of the frame are the rows of the step, in ascending order of their IDs. IDs may
    // have gaps (atoms that are not dumped, or deleted), so the order is found from the IDs.
    // The IDs are stored once one of them differs from its row + 1. Ascending IDs 1..N need no
    // ID storage at all, and the rank of each row is its index. Ascending IDs with gaps store
    // their IDs only until the step ends, and need no permutation.
    std::vector<int64_t> ids;
    bool implicit_ids = true;
    bool ascending = true;
    optional<int64_t> previous_id;

    for (size_t i = 0; i < natoms; ++i) {
        auto line = file_.readline();
        auto splitted = split(line, ' ');
        if (splitted.size() != fields.size()) {
            throw format_error(
                "LAMMPS atom line has wrong number of fields: expected {} got {}",
                fields.size(), splitted.size()
            );
        }

        size_t row = i;
        if (atomid_column) {
            // LAMMPS uses atom IDs that start with 1; the atoms are ordered by ID after the loop
            auto id = parse_atom_id(splitted[*atomid_column]);
            if (id < 1) {
                throw format_error("LAMMPS atom IDs must be positive, got {}", id);
            }
            if (previous_id && id <= *previous_id) {
                ascending = false;
            }
            previous_id = id;
            if (implicit_ids && id != static_cast<int64_t>(i) + 1) {
                implicit_ids = false;
                ids.reserve(natoms);
                for (size_t prior = 0; prior < i; ++prior) {
                    ids.push_back(static_cast<int64_t>(prior) + 1);
                }
            }
            if (!implicit_ids) {
                ids.push_back(id);
            }
        }

        auto& atom = frame[row];
        for (size_t j = 0; j < fields.size(); ++j) {
            switch (fields[j].kind) {
            case TYPE:
                atom.set_type(std::string(splitted[j]));
                break;
            case ELEMENT:
                atom.set_name(std::string(splitted[j]));
                break;
            case MASS:
                atom.set_mass(parse<double>(splitted[j]));
                break;
            case POSX:
                if (use_pos_repr == WRAPPED) {
                    positions[row][0] = parse<double>(splitted[j]);
                }
                break;
            case POSY:
                if (use_pos_repr == WRAPPED) {
                    positions[row][1] = parse<double>(splitted[j]);
                }
                break;
            case POSZ:
                if (use_pos_repr == WRAPPED) {
                    positions[row][2] = parse<double>(splitted[j]);
                }
                break;
            case POSXS:
                if (use_pos_repr == SCALED) {
                    // store scaled position (same for POSYS and POSZS)
                    // transform at the end when all three coordinates are known
                    positions[row][0] = parse<double>(splitted[j]);
                }
                break;
            case POSYS:
                if (use_pos_repr == SCALED) {
                    positions[row][1] = parse<double>(splitted[j]);
                }
                break;
            case POSZS:
                if (use_pos_repr == SCALED) {
                    positions[row][2] = parse<double>(splitted[j]);
                }
                break;
            case POSXU:
                if (use_pos_repr == UNWRAPPED) {
                    positions[row][0] = parse<double>(splitted[j]);
                }
                break;
            case POSYU:
                if (use_pos_repr == UNWRAPPED) {
                    positions[row][1] = parse<double>(splitted[j]);
                }
                break;
            case POSZU:
                if (use_pos_repr == UNWRAPPED) {
                    positions[row][2] = parse<double>(splitted[j]);
                }
                break;
            case POSXSU:
                if (use_pos_repr == SCALED_UNWRAPPED) {
                    // store scaled position (same for POSYSU and POSZSU)
                    // transform at the end when all three coordinates are known
                    positions[row][0] = parse<double>(splitted[j]);
                }
                break;
            case POSYSU:
                if (use_pos_repr == SCALED_UNWRAPPED) {
                    positions[row][1] = parse<double>(splitted[j]);
                }
                break;
            case POSZSU:
                if (use_pos_repr == SCALED_UNWRAPPED) {
                    positions[row][2] = parse<double>(splitted[j]);
                }
                break;
            case IMGX:
                assert(images);
                (*images)[row][0] = parse<int>(splitted[j]);
                break;
            case IMGY:
                assert(images);
                (*images)[row][1] = parse<int>(splitted[j]);
                break;
            case IMGZ:
                assert(images);
                (*images)[row][2] = parse<int>(splitted[j]);
                break;
            case VELX:
                assert(velocities);
                (*velocities)[row][0] = parse<double>(splitted[j]);
                break;
            case VELY:
                assert(velocities);
                (*velocities)[row][1] = parse<double>(splitted[j]);
                break;
            case VELZ:
                assert(velocities);
                (*velocities)[row][2] = parse<double>(splitted[j]);
                break;
            case CHARGE: {
                double charge = parse<double>(splitted[j]);
                atom.set_charge(charge);
            } break;
            case ATOMID:
                break;
            case CUSTOM:
                try {
                    // LAMMPS should always write double values
                    atom.set(fields[j].name, parse<double>(splitted[j]));
                } catch (const Error&) {
                    // use the string value as fallback
                    atom.set(fields[j].name, std::string(splitted[j]));
                }
                break;
            default:
                unreachable();
            }
        }
    }

    if (atomid_column && ascending) {
        std::vector<int64_t>().swap(ids);
    }
    if (atomid_column && !ascending) {
        // the IDs are not in ascending order: move the atoms to the ranks of their IDs. The order
        // only changes with the IDs, so it is kept for the next step with the same IDs. The new
        // order is complete before the cache is replaced; the replacement is by moves, which do
        // not throw, so that the cache always holds an order and the IDs it was made from.
        if (ids != previous_ids_) {
            auto order = rows_by_id(ids);
            previous_order_ = std::move(order);
            previous_ids_ = std::move(ids);
        } else {
            std::vector<int64_t>().swap(ids);
        }
        const auto& order = previous_order_;

        // Slot r gets the atom of row order[r]. Following the cycles of this permutation, a cycle
        // of k elements takes k - 1 swaps, and moves every atom of the cycle to its slot; the
        // visited bits mark the elements already placed. The permutation copies no input text.
        std::vector<bool> visited(natoms, false);
        for (size_t start = 0; start < natoms; ++start) {
            if (visited[start]) {
                continue;
            }
            visited[start] = true;
            size_t current = start;
            size_t next = order[current];
            while (next != start) {
                std::swap(frame[current], frame[next]);
                std::swap(positions[current], positions[next]);
                if (velocities) {
                    std::swap((*velocities)[current], (*velocities)[next]);
                }
                if (images) {
                    std::swap((*images)[current], (*images)[next]);
                }
                visited[next] = true;
                current = next;
                next = order[current];
            }
        }
    }

    if (use_pos_repr == SCALED || use_pos_repr == SCALED_UNWRAPPED) {
        // all atoms currently know their scales position
        // transform the scaled coordinates to a non-scaled representation
        auto matrix = frame.cell().matrix();
        for (size_t i = 0; i < natoms; ++i) {
            // x = xlo + xs * (xhi - xlo) + ys * xy + zs * xz
            positions[i][0] = origin[0] + positions[i][0] * matrix[0][0] +
                              positions[i][1] * matrix[1][0] + positions[i][2] * matrix[2][0];
            // y = ylo + ys * (yhi - ylo) + z * yz
            positions[i][1] =
                origin[1] + positions[i][1] * matrix[1][1] + positions[i][2] * matrix[2][1];
            // z = zlo + zs * (zhi - zlo)
            positions[i][2] = origin[2] + positions[i][2] * matrix[2][2];
            if (images && use_pos_repr != SCALED_UNWRAPPED) {
                // unwrap coordinates by using image data
                unwrap(positions[i], (*images)[i], matrix);
            }
        }
    } else if (images && use_pos_repr != UNWRAPPED) {
        // unwrap coordinates by using image data
        auto matrix = frame.cell().matrix();
        for (size_t i = 0; i < natoms; ++i) {
            unwrap(positions[i], (*images)[i], matrix);
        }
    }

    if (use_pos_repr == UNWRAPPED || use_pos_repr == SCALED_UNWRAPPED || images) {
        frame.set("is_unwrapped", true);
    }
    else {
        frame.set("is_unwrapped", false);
    }
}

static optional<size_t> parse_lammps_type(const std::string& type_str) {
    if (type_str.empty()) {
        return nullopt;
}
    try {
        int type = parse<int>(type_str);
        if (type > 0) {
            return static_cast<size_t>(type);
        }
    } catch (const Error&) {  // NOLINT(bugprone-empty-catch)
        // parsing errors indicate invalid types
    }
    return nullopt;
}

void LAMMPSTrajectoryFormat::write_next(const Frame& frame) {
    // use angstrom and femtosecond as default
    file_.print("ITEM: UNITS\n{:s}\n",
                frame.get<Property::STRING>("lammps_units").value_or("real"));
    if (frame.get("time")) {
        file_.print("ITEM: TIME\n{:.16g}\n", (*frame.get("time")).as_double());
    }

    auto step = frame.get("simulation_step").value_or(frame.index()).as_double();
    file_.print("ITEM: TIMESTEP\n{:d}\n", static_cast<uint64_t>(step));
    file_.print("ITEM: NUMBER OF ATOMS\n{:d}\n", frame.size());

    const auto& cell = frame.cell();
    if (cell.shape() == UnitCell::ORTHORHOMBIC || cell.shape() == UnitCell::INFINITE) {
        file_.print("ITEM: BOX BOUNDS pp pp pp\n");
        auto lengths = cell.lengths();
        // print zeros if the cell is infinite, this line is still required
        file_.print("{:-1.12e} {:-1.12e}\n", 0.0, lengths[0]);
        file_.print("{:-1.12e} {:-1.12e}\n", 0.0, lengths[1]);
        file_.print("{:-1.12e} {:-1.12e}\n", 0.0, lengths[2]);
    } else { // Triclinic
        const auto& matrix = cell.matrix();
        if (!is_lower_triangular(matrix)) {
            throw format_error("unsupported triclinic but non lower-triangular cell "
                               "matrix in LAMMPS writer");
        }
        file_.print("ITEM: BOX BOUNDS xy xz yz pp pp pp\n");
        file_.print("{:-1.12e} {:-1.12e} {:-1.12e}\n", 0.0, matrix[0][0], matrix[1][0]);
        file_.print("{:-1.12e} {:-1.12e} {:-1.12e}\n", 0.0, matrix[1][1], matrix[2][0]);
        file_.print("{:-1.12e} {:-1.12e} {:-1.12e}\n", 0.0, matrix[2][2], matrix[2][1]);
    }

    bool has_names = false;
    for (size_t i = 0; i < frame.size(); ++i) {
        const auto& atom = frame[i];
        if (!atom.name().empty()) {
            has_names = true;
            break;
        }
    }

    const auto& positions = frame.positions();
    auto velocities = frame.velocities();
    file_.print("ITEM: ATOMS id xu yu zu type"); // write unwrapped positions
    if (has_names) {
        file_.print(" element");
    }
    file_.print(" mass q");
    if (velocities) {
        file_.print(" vx vy vz");
    }
    file_.print("\n");
    for (size_t i = 0; i < frame.size(); ++i) {
        const auto& atom = frame[i];
        // LAMMPS uses atom IDs that start with 1
        file_.print("{:d} {:g} {:g} {:g}", i + 1, positions[i][0], positions[i][1],
                    positions[i][2]);
        auto type = parse_lammps_type(atom.type());
        if (type && (min_numeric_type_ == 0 || *type <= min_numeric_type_)) {
            // a valid numeric type and no other invalid types encountered previously
            file_.print(" {:d}", *type);
            if (*type > max_numeric_type_) {
                max_numeric_type_ = *type;
            }
        } else {
            // use a generated numeric type because trajectory contains invalid types
            auto search = type_list_.find(atom.type());
            if (search != type_list_.end()) {
                // type has already a numeric type
                file_.print(" {:d}", search->second);
            } else {
                // a new type to generate a numeric type for
                min_numeric_type_ = max_numeric_type_;
                ++max_numeric_type_;
                type_list_.emplace(atom.type(), max_numeric_type_);
                file_.print(" {:d}", max_numeric_type_);
                warning("LAMMPS writer",
                        "trajectory with invalid types: generated type for '{}' is {}", atom.type(),
                        max_numeric_type_);
            }
        }
        if (has_names) {
            file_.print(" {:s}", atom.name());
        }
        file_.print(" {:g} {:g}", atom.mass(), atom.charge());
        if (velocities) {
            const auto& v = (*velocities)[i];
            file_.print(" {:g} {:g} {:g}", v[0], v[1], v[2]);
        }
        file_.print("\n");
    }
}

optional<uint64_t> LAMMPSTrajectoryFormat::forward() {
    auto position = file_.tellpos();
    size_t natoms = 0;

    auto line = file_.readline();
    if (trim(line).empty() || file_.eof()) {
        // no more data to read, so give up here
        return nullopt;
    }
    auto item = get_item(line);
    while (!file_.eof() && (!item || *item != "NUMBER OF ATOMS")) {
        line = file_.readline();
        item = get_item(line);
    }
    if (!item || *item != "NUMBER OF ATOMS") {
        throw format_error(
            "could not find 'ITEM: NUMBER OF ATOMS' in LAMMPS trajectory"
        );
    }

    try {
        line = file_.readline();
        natoms = parse<size_t>(trim(line));
    } catch (const Error&) {
        throw format_error(
            "could not parse the number of atoms in '{}' for LAMMPS trajectory",
            line
        );
    }

    // read the box
    for (size_t i = 0; i < 4; ++i) {
        line = file_.readline();
        if (file_.eof()) {
            throw format_error(
                "could not read box data in LAMMPS trajectory: not enough lines in the file"
            );
        }

        if (i == 0) {
            item = get_item(line);
            if (!item || item->substr(0, 10) != "BOX BOUNDS") {
                throw format_error(
                    "expected 'ITEM: BOX BOUNDS' after the number of atoms in "
                    "LAMMPS trajectory, got '{}'", line
                );
            }
        }
    }

    line = file_.readline();
    item = get_item(line);
    if (!item || item->substr(0, 5) != "ATOMS") {
        throw format_error(
            "could not read atom header for LAMMPS trajectory in this line: '{}'",
            line
        );
    }

    for (size_t i = 0; i < natoms; ++i) {
        file_.readline();
        if (file_.eof()) {
            throw format_error(
                "this file does not contain enough lines in ATOMS section for LAMMPS trajectory"
            );
        }
    }

    return position;
}
