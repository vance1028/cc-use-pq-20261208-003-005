#include "tests/support.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>

namespace {
using namespace fixture;
using namespace thermal;

constexpr double pi = 3.14159265358979323846;

void rotated_tensor_rotates_principal_axes() {
    const auto t = rotated_tensor(9, 1, 30.0);
    near(t.kxx, 9 * 0.75 + 1 * 0.25, 1e-14, "Kxx rotation");
    near(t.kyy, 9 * 0.25 + 1 * 0.75, 1e-14, "Kyy rotation");
    near(t.kxy, 8 * 0.25 * std::sqrt(3.0), 1e-14, "Kxy rotation");
    const auto axis = rotated_tensor(4, 2, 0.0);
    near(axis.kxx, 4, 0, "zero angle Kxx");
    near(axis.kyy, 2, 0, "zero angle Kyy");
    near(axis.kxy, 0, 0, "zero angle Kxy");
    const auto swapped = rotated_tensor(9, 1, 90.0);
    near(swapped.kxx, 1, 1e-14, "90 degree swaps Kxx");
    near(swapped.kyy, 9, 1e-14, "90 degree swaps Kyy");
    near(swapped.kxy, 0, 1e-14, "90 degree has no cross term");
    // Invariants of a similarity transform.
    const auto r = rotated_tensor(7.5, 2.25, 37.0);
    near(r.kxx * r.kyy - r.kxy * r.kxy, 7.5 * 2.25, 1e-12, "determinant invariant");
    near(r.kxx + r.kyy, 7.5 + 2.25, 1e-12, "trace invariant");
}

void explicit_zero_angle_keeps_legacy_discretisation() {
    auto legacy = uniform(3, 3);
    auto angled = uniform(3, 3);
    angled.zones[0].angle = 0.0;
    const auto a = simulate(legacy);
    const auto b = simulate(angled);
    check(b.field == a.field, "explicit zero angle is bit-identical to the legacy plan");
    check(b.history[0].zones[0].heat.boundary == a.history[0].zones[0].heat.boundary,
          "legacy wall ledger unchanged");
    validate_plan(angled);
    const auto mesh = build_mesh(angled);
    check(mesh.cross_links.empty() && !mesh.rotated, "zero angle builds no cross structure");
}

void ninety_degree_rotation_swaps_axis_conductivities() {
    auto aligned = uniform(4, 3);
    aligned.zones[0].kx = 9;
    aligned.zones[0].ky = 2;
    aligned.phases[0].boundaries[0] = {BoundaryKind::temperature, 290, 0};
    aligned.phases[0].boundaries[1] = {BoundaryKind::temperature, 310, 0};
    auto rotated = aligned;
    rotated.zones[0].kx = 2;
    rotated.zones[0].ky = 9;
    rotated.zones[0].angle = 90.0;
    const auto a = simulate(aligned);
    const auto b = simulate(rotated);
    for (std::size_t i = 0; i < a.field.size(); ++i) {
        near(b.field[i], a.field[i], 1e-10, "rotated 90 degrees matches axis swap");
    }
    validate_plan(rotated);
    const auto mesh = build_mesh(rotated);
    check(mesh.rotated, "90 degree rotation takes the rotated mesh path");
}

// Manufactured field T = 300 + sin(pi x) sin(pi y). It equals the reference
// temperature on every wall, so each Dirichlet face is exact at the boundary.
double manufactured_x(std::size_t i, std::size_t n) {
    return (static_cast<double>(i) + 0.5) / n;
}
double manufactured_y(std::size_t j, std::size_t n) {
    return (static_cast<double>(j) + 0.5) / n;
}
double manufactured_temperature(double x, double y) {
    return room + std::sin(pi * x) * std::sin(pi * y);
}
// Steady balance is div(K grad T) + S = 0, hence S = -div(K grad T).
double manufactured_source(double x, double y, const Tensor& t) {
    const double pi2 = pi * pi;
    const auto spatial = std::sin(pi * x) * std::sin(pi * y);
    const auto corner = std::cos(pi * x) * std::cos(pi * y);
    return (t.kxx + t.kyy) * pi2 * spatial - 2.0 * t.kxy * pi2 * corner;
}

struct ManufacturedResult {
    double rms_error;
    std::vector<double> boundary_energy;
};

ManufacturedResult run_manufactured(std::size_t n, double kp, double kn, double angle) {
    auto p = rotated_square(n, kp, kn, angle);
    const auto tensor = rotated_tensor(kp, kn, angle);
    p.step = 1000000;
    // One patch per wall face so each Dirichlet value is exact at its face
    // midpoint; patch order groups the four sides west, east, south, north.
    p.patches.clear();
    for (std::size_t k = 0; k < n; ++k) {
        p.patches.push_back({"w" + std::to_string(k), Side::west, k, k + 1});
    }
    for (std::size_t k = 0; k < n; ++k) {
        p.patches.push_back({"e" + std::to_string(k), Side::east, k, k + 1});
    }
    for (std::size_t k = 0; k < n; ++k) {
        p.patches.push_back({"s" + std::to_string(k), Side::south, k, k + 1});
    }
    for (std::size_t k = 0; k < n; ++k) {
        p.patches.push_back({"n" + std::to_string(k), Side::north, k, k + 1});
    }
    p.phases[0].boundaries.assign(4 * n, Boundary{});
    for (std::size_t k = 0; k < n; ++k) {
        const double c = (static_cast<double>(k) + 0.5) / n;
        p.phases[0].boundaries[k] = {BoundaryKind::temperature,
                                     manufactured_temperature(0.0, c), 0};
        p.phases[0].boundaries[n + k] = {BoundaryKind::temperature,
                                         manufactured_temperature(1.0, c), 0};
        p.phases[0].boundaries[2 * n + k] = {BoundaryKind::temperature,
                                             manufactured_temperature(c, 0.0), 0};
        p.phases[0].boundaries[3 * n + k] = {BoundaryKind::temperature,
                                             manufactured_temperature(c, 1.0), 0};
    }
    p.phases[0].duration = 2 * p.step;
    for (std::size_t y = 0; y < n; ++y) {
        for (std::size_t x = 0; x < n; ++x) {
            const auto id = p.grid.index(x, y);
            const auto cx = manufactured_x(x, n);
            const auto cy = manufactured_y(y, n);
            p.zones[id].initial = manufactured_temperature(cx, cy);
            p.phases[0].sources[id] = manufactured_source(cx, cy, tensor);
        }
    }
    const auto result = simulate(p);
    double squared = 0;
    for (std::size_t y = 0; y < n; ++y) {
        for (std::size_t x = 0; x < n; ++x) {
            const auto error = result.field[p.grid.index(x, y)]
                             - manufactured_temperature(manufactured_x(x, n), manufactured_y(y, n));
            squared += error * error;
        }
    }
    ManufacturedResult summary;
    summary.rms_error = std::sqrt(squared / p.grid.size());
    summary.boundary_energy.assign(4, 0.0);
    const auto& patch_heat = result.history[0].patch_heat;
    for (std::size_t side = 0; side < 4; ++side) {
        for (std::size_t k = 0; k < n; ++k) {
            summary.boundary_energy[side] += patch_heat[side * n + k];
        }
    }
    return summary;
}

double analytic_boundary_energy(std::size_t patch, std::size_t n, const Tensor& t,
                                double depth, double elapsed_s) {
    // Midpoint quadrature of the exact steady normal flux, scaled to the
    // simulated duration and extrusion depth.
    // T = room + sin(pi x) sin(pi y).
    double energy = 0;
    const double h = 1.0 / n;
    const auto flux = [&](double x, double y) {
        const auto tdx = pi * std::cos(pi * x) * std::sin(pi * y);
        const auto tdy = pi * std::sin(pi * x) * std::cos(pi * y);
        const auto qx = -(t.kxx * tdx + t.kxy * tdy);
        const auto qy = -(t.kxy * tdx + t.kyy * tdy);
        switch (patch) {
        case 0: return qx;                        // west, inward normal +x
        case 1: return -qx;                       // east, inward normal -x
        case 2: return qy;                        // south, inward normal +y
        default: return -qy;                      // north, inward normal -y
        }
    };
    for (std::size_t k = 0; k < n; ++k) {
        const double c = (static_cast<double>(k) + 0.5) * h;
        if (patch == 0 || patch == 1) {
            const double x = patch == 0 ? 0.0 : 1.0;
            energy += h * flux(x, c);
        } else {
            const double y = patch == 2 ? 0.0 : 1.0;
            energy += h * flux(c, y);
        }
    }
    return energy * depth * elapsed_s;
}

void manufactured_solution_converges_second_order() {
    const double kp = 9, kn = 1.5, angle = 30;
    const auto r4 = run_manufactured(4, kp, kn, angle);
    const auto r8 = run_manufactured(8, kp, kn, angle);
    const auto r16 = run_manufactured(16, kp, kn, angle);
    std::cout << "rotated spatial RMS errors K: " << r4.rms_error << ' '
              << r8.rms_error << ' ' << r16.rms_error << '\n';
    check(r4.rms_error / r8.rms_error > 3.2 && r4.rms_error / r8.rms_error < 4.3,
          "second-order rotated convergence after first refinement");
    check(r8.rms_error / r16.rms_error > 3.2 && r8.rms_error / r16.rms_error < 4.3,
          "second-order rotated convergence after second refinement");
    check(r16.rms_error < 0.01, "fine-grid rotated manufactured accuracy");

    const auto tensor = rotated_tensor(kp, kn, angle);
    for (std::size_t patch = 0; patch < 4; ++patch) {
        const auto expected = analytic_boundary_energy(patch, 16, tensor, 1.0, 2000.0);
        near(r16.boundary_energy[patch], expected,
             0.03 * std::max(1.0, std::abs(expected)), "rotated wall flux matches analytic normal");
    }
}

void pure_cross_tensor_still_carries_boundary_flux() {
    // 45 degrees with strongly contrasting principal conductivities gives a
    // large off-diagonal term, exercising the wall tangential couplings.
    const auto r4 = run_manufactured(4, 16, 1, 45);
    const auto r8 = run_manufactured(8, 16, 1, 45);
    const auto r16 = run_manufactured(16, 16, 1, 45);
    std::cout << "cross-dominated RMS errors K: " << r4.rms_error << ' '
              << r8.rms_error << ' ' << r16.rms_error << '\n';
    check(r4.rms_error / r8.rms_error > 3.0 && r8.rms_error / r16.rms_error > 3.0,
          "cross-dominated manufactured convergence");
    const auto tensor = rotated_tensor(16, 1, 45);
    for (std::size_t patch = 0; patch < 4; ++patch) {
        const auto expected = analytic_boundary_energy(patch, 16, tensor, 1.0, 2000.0);
        near(r16.boundary_energy[patch], expected,
             0.04 * std::max(1.0, std::abs(expected)), "cross-dominated wall flux");
    }
}

void insulated_patch_stays_sealed_under_rotation() {
    auto p = rotated_square(6, 12, 1, 35);
    // Split the north side into a temperature strip and an insulated strip so
    // the condition junction sits on an anisotropic wall.
    p.patches = {{"west", Side::west, 0, 6}, {"east", Side::east, 0, 6},
                 {"south", Side::south, 0, 6},
                 {"north_cold", Side::north, 0, 3}, {"north_sealed", Side::north, 3, 6}};
    p.step = 2000;
    p.phases[0].duration = 3 * p.step;
    p.phases[0].boundaries = {{BoundaryKind::temperature, 290, 0},
                              {BoundaryKind::convection, 295, 4},
                              {BoundaryKind::flux, 30, 0},
                              {BoundaryKind::temperature, 288, 0},
                              {BoundaryKind::insulated, 0, 0}};
    const auto result = simulate(p);
    const auto& heat = result.history[0];
    near(heat.patch_heat[4], 0, 0, "insulated north strip has exactly zero net normal transfer");
    check(heat.zones.size() == 36u, "per-cell zones retained");
    double zone_boundary = 0;
    for (const auto& zone : heat.zones) {
        near(zone.heat.error(), 0, 1e-9, "rotated zone energy closure");
        zone_boundary += zone.heat.boundary;
    }
    double patch_total = 0;
    for (auto value : heat.patch_heat) {
        patch_total += value;
    }
    near(patch_total, zone_boundary, 1e-9, "patch ledger reconciles through rotated corner");
    // The prescribed south flux must survive the rotated stencil unchanged:
    // 30 W/m^2 over six faces of width 1/6 m (total width 1 m), unit depth,
    // for a 6000 ms = 6 s phase gives 30 * 1 * 6 = 180 J.
    near(heat.patch_heat[2], 30.0 * 1.0 * 6.0, 1e-11,
         "prescribed flux unaffected by rotation");
}

void rotated_interface_exchanges_equal_and_opposite_energy() {
    auto p = uniform(2, 2);
    p.grid.width = 2;
    p.grid.height = 2;
    p.zones = {{"ply_a", 0, 1, 0, 2, 10, 2, 50, 350, 400},
               {"ply_b", 1, 2, 0, 2, 6, 3, 70, 290, 400}};
    p.zones[0].angle = 30;
    p.zones[1].angle = -45;
    p.phases[0].sources = {0, 0};
    const auto result = simulate(p);
    const auto& zones = result.history[0].zones;
    near(zones[0].heat.exchange, -zones[1].heat.exchange, 1e-10,
         "rotated interface transfer is equal and opposite");
    near(zones[0].heat.error(), 0, 1e-10, "rotated zone A closure");
    near(zones[1].heat.error(), 0, 1e-10, "rotated zone B closure");
    near(zones[0].heat.change() + zones[1].heat.change(), 0, 1e-10,
         "sealed rotated assembly conserves total inventory");
    check(!build_mesh(p).cross_links.empty(), "corner couplings span the rotated interface");
}

void rotated_columns_are_paired_correctly_by_corner_links() {
    // A linear field in y crosses the full 1D column: with zero y-gradient
    // boundary response, an insulated rotated slab must preserve total energy.
    auto p = uniform(1, 3);
    p.grid.height = 3;
    p.zones[0].kx = 8;
    p.zones[0].ky = 2;
    p.zones[0].angle = 45;
    p.phases[0].boundaries.assign(4, Boundary{});
    const auto result = simulate(p);
    near(result.history[0].zones[0].heat.change(), 0, 1e-12,
         "fully insulated rotated slab keeps its inventory");
    for (auto value : result.history[0].patch_heat) {
        near(value, 0, 0, "no wall transfer appears through an insulated face");
    }
}

void temperature_insulated_corner_drops_only_the_shared_coupling() {
    // Single rotated slab whose south side splits into a temperature strip and
    // an insulated strip. The boundary corner where the two conditions meet
    // must drop its tangential coupling on both ends, while corners internal
    // to the temperature strip stay active.
    constexpr std::size_t n = 5;
    auto p = rotated_square(n, 10, 1, 40);
    p.patches = {{"west", Side::west, 0, n}, {"east", Side::east, 0, n},
                 {"south_cold", Side::south, 0, 2}, {"south_sealed", Side::south, 2, n},
                 {"north", Side::north, 0, n}};
    p.phases[0].boundaries = {{BoundaryKind::temperature, 290, 0},
                              {BoundaryKind::temperature, 290, 0},
                              {BoundaryKind::temperature, 290, 0},
                              {BoundaryKind::insulated, 0, 0},
                              {BoundaryKind::temperature, 292, 0}};
    validate_plan(p);
    const auto mesh = build_mesh(p);
    const auto loads = build_loads(p, mesh, 0);
    // Geometric wall couplings exist for every shared boundary corner.
    check(mesh.wall_cross.size() == 4 * (n - 1), "one geometric corner coupling per wall corner");
    // The corner between south offsets 1 and 2 joins the temperature strip to
    // the insulated strip and must be absent from the active set.
    for (const auto& link : loads.wall_cross) {
        const bool touches_sealed =
            (link.patch_a == 3 || link.patch_b == 3);
        check(!touches_sealed, "no active tangential coupling reaches the insulated strip");
    }
    const auto result = simulate(p);
    const auto& heat = result.history[0];
    near(heat.patch_heat[3], 0, 0, "insulated strip reports exactly zero net normal heat");
    // Global closure: summed zone exchange cancels and boundary equals patches.
    double total_exchange = 0, total_boundary = 0, total_patch = 0;
    for (const auto& zone : heat.zones) {
        total_exchange += zone.heat.exchange;
        total_boundary += zone.heat.boundary;
        near(zone.heat.error(), 0, 1e-9, "corner-junction zone closure");
    }
    for (auto value : heat.patch_heat) {
        total_patch += value;
    }
    near(total_exchange, 0, 1e-9, "tangential couplings stay internal and cancel");
    near(total_patch, total_boundary, 1e-9, "patch tally matches boundary inventory at the junction");
}

void plan_reader_accepts_optional_angle() {
    const std::string text = R"(thermal-plan 1
mesh 2 1 1 1 1
step 5
zone plain 0 1 0 1 1 2 10 300 310
zone angled 1 2 0 1 1 2 10 300 310 22.5
patch west west 0 1
patch east east 0 1
patch south south 0 2
patch north north 0 2
phase hold 5
power plain 0
power angled 0
edge west insulated
edge east insulated
edge south insulated
edge north insulated
end
)";
    const auto p = parse(text);
    near(p.zones[0].angle, 0, 0, "missing angle defaults to zero");
    near(p.zones[1].angle, 22.5, 1e-15, "trailing angle token parsed");
    check(build_mesh(p).rotated, "one rotated zone enables the rotated operator");
    rejects([&] { parse(replace_once(text, "22.5", "361")); }, "zone properties");
    rejects([&] { parse(replace_once(text, "22.5", "nan")); }, "invalid number");
}

}

int main() {
    return fixture::run([] {
        rotated_tensor_rotates_principal_axes();
        explicit_zero_angle_keeps_legacy_discretisation();
        ninety_degree_rotation_swaps_axis_conductivities();
        manufactured_solution_converges_second_order();
        pure_cross_tensor_still_carries_boundary_flux();
        insulated_patch_stays_sealed_under_rotation();
        temperature_insulated_corner_drops_only_the_shared_coupling();
        rotated_interface_exchanges_equal_and_opposite_energy();
        rotated_columns_are_paired_correctly_by_corner_links();
        plan_reader_accepts_optional_angle();
    });
}
