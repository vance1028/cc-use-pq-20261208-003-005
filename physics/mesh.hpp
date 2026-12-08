#pragma once

#include "plans/plan.hpp"

#include <vector>

namespace thermal {

constexpr std::size_t no_face = static_cast<std::size_t>(-1);

struct Contact {
    std::size_t a{};
    std::size_t b{};
    double conductance{};
};

struct WallFace {
    std::size_t cell{};
    std::size_t patch{};
    double area{};
    double conduction{};
};

// One tangential cross-diffusion coupling along a wall, associated with a
// single boundary grid corner. It is stored once per corner rather than once
// per face half-segment so boundary corners are never double counted.
struct WallCross {
    std::size_t cell_a{};
    std::size_t cell_b{};
    // Patches owning the wall faces of cell_a and cell_b at this corner.
    std::size_t patch_a{};
    std::size_t patch_b{};
    // Signed conductance (sign of the outward normal convention).
    double conductance{};
};

struct Mesh {
    std::vector<double> capacities;
    std::vector<Contact> contacts;
    std::vector<WallFace> walls;
    // Diagonal corner couplings of the rotated cross-diffusion operator.
    // Empty when every zone has a zero principal-axis angle, leaving the
    // legacy five-point discretisation bit-for-bit unchanged.
    std::vector<Contact> cross_links;
    // Tangential cross-diffusion couplings along the four walls, one per
    // boundary grid corner shared by two wall cells.
    std::vector<WallCross> wall_cross;
    bool rotated{};
};

Mesh build_mesh(const Plan& plan);
std::vector<double> initial_field(const Plan& plan);

struct WallLaw {
    double conductance{};
    double temperature{};
    double drive{};
    double incoming(double cell_temperature) const noexcept;
};

struct Loads {
    std::vector<double> source_watts;
    std::vector<WallLaw> wall_laws;
    // Active tangential wall cross couplings for the current phase. Empty for
    // axis-aligned materials and on insulated/flux patches, so a sealed wall
    // keeps exactly zero net normal transfer.
    std::vector<WallCross> wall_cross;
};

Loads build_loads(const Plan& plan, const Mesh& mesh, std::size_t phase);

}
