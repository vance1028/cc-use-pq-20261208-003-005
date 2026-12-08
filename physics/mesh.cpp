#include "physics/mesh.hpp"

#include <stdexcept>

namespace thermal {
namespace {

bool normal_x(Side side) {
    return side == Side::west || side == Side::east;
}

double face_conductance(double half_width, double area, double left, double right) {
    return area / (half_width / left + half_width / right);
}

std::size_t wall_cell(const Grid& grid, Side side, std::size_t offset) {
    switch (side) {
    case Side::west: return grid.index(0, offset);
    case Side::east: return grid.index(grid.nx - 1, offset);
    case Side::south: return grid.index(offset, 0);
    case Side::north: return grid.index(offset, grid.ny - 1);
    }
    throw std::logic_error("invalid wall side");
}

// Average off-diagonal conductivity around a grid corner. Boundary corners
// average only the cells that actually meet there.
double corner_kxy(const Plan& plan, const std::vector<Tensor>& tensors,
                  std::size_t x, std::size_t y) {
    const auto& g = plan.grid;
    double sum = 0;
    std::size_t count = 0;
    const auto add = [&](std::size_t i, std::size_t j) {
        sum += tensors[g.index(i, j)].kxy;
        ++count;
    };
    if (x > 0 && y > 0) add(x - 1, y - 1);
    if (x < g.nx && y > 0) add(x, y - 1);
    if (x > 0 && y < g.ny) add(x - 1, y);
    if (x < g.nx && y < g.ny) add(x, y);
    return sum / static_cast<double>(count);
}

void add_contact(const Plan& plan, Mesh& mesh, std::size_t a, std::size_t b, bool x_axis,
                 const std::vector<Tensor>& tensors) {
    const auto& left = plan.zones[plan.cell_zones[a]];
    const auto& right = plan.zones[plan.cell_zones[b]];
    const auto& g = plan.grid;
    double conductance;
    if (!mesh.rotated) {
        if (x_axis) {
            conductance = face_conductance(g.dx() / 2, g.dy() * g.depth, left.kx, right.kx);
        } else {
            conductance = face_conductance(g.dy() / 2, g.dx() * g.depth, left.ky, right.ky);
        }
    } else if (x_axis) {
        conductance = face_conductance(g.dx() / 2, g.dy() * g.depth,
                                       tensors[a].kxx, tensors[b].kxx);
    } else {
        conductance = face_conductance(g.dy() / 2, g.dx() * g.depth,
                                       tensors[a].kyy, tensors[b].kyy);
    }
    mesh.contacts.push_back({a, b, conductance});
}

WallLaw wall_law(const WallFace& face, const Boundary& bc) {
    switch (bc.kind) {
    case BoundaryKind::insulated:
        return {};
    case BoundaryKind::flux:
        return {0, 0, face.area * bc.value};
    case BoundaryKind::temperature:
        return {face.conduction, bc.value, 0};
    case BoundaryKind::convection: {
        const double film = face.area * bc.coefficient;
        const double g = 1.0 / (1.0 / face.conduction + 1.0 / film);
        return {g, bc.value, 0};
    }
    }
    throw std::logic_error("invalid wall condition");
}

bool cross_active(const Boundary& bc) {
    return bc.kind == BoundaryKind::temperature || bc.kind == BoundaryKind::convection;
}

}

Mesh build_mesh(const Plan& plan) {
    const auto& g = plan.grid;
    Mesh mesh;
    mesh.capacities.resize(g.size());
    mesh.contacts.reserve(g.ny * (g.nx - 1) + g.nx * (g.ny - 1));
    mesh.walls.reserve(2 * (g.nx + g.ny));

    std::vector<Tensor> tensors;
    for (const auto& zone : plan.zones) {
        if (zone.angle != 0.0) {
            mesh.rotated = true;
            break;
        }
    }
    if (mesh.rotated) {
        tensors.resize(g.size());
        for (std::size_t i = 0; i < g.size(); ++i) {
            const auto& z = plan.zones[plan.cell_zones[i]];
            tensors[i] = rotated_tensor(z.kx, z.ky, z.angle);
        }
        mesh.cross_links.reserve(2 * (g.nx - 1) * (g.ny - 1));
    }

    for (std::size_t j = 0; j < g.ny; ++j) {
        for (std::size_t i = 0; i < g.nx; ++i) {
            const auto a = g.index(i, j);
            mesh.capacities[a] = g.volume() * plan.zones[plan.cell_zones[a]].capacity;
            if (i + 1 < g.nx) {
                add_contact(plan, mesh, a, a + 1, true, tensors);
            }
            if (j + 1 < g.ny) {
                add_contact(plan, mesh, a, a + g.nx, false, tensors);
            }
        }
    }

    // Diagonal corner couplings representing the symmetric conservative
    // cross-diffusion stencil d*kxy/2 on each interior grid corner.
    if (mesh.rotated) {
        for (std::size_t y = 1; y < g.ny; ++y) {
            for (std::size_t x = 1; x < g.nx; ++x) {
                const double kappa = corner_kxy(plan, tensors, x, y);
                if (kappa == 0.0) {
                    continue;
                }
                const double conductance = g.depth * kappa / 2.0;
                const auto southeast = g.index(x, y);
                const auto northwest = g.index(x - 1, y - 1);
                const auto northeast = g.index(x, y - 1);
                const auto southwest = g.index(x - 1, y);
                mesh.cross_links.push_back({southeast, northwest, conductance});
                mesh.cross_links.push_back({southwest, northeast, -conductance});
            }
        }
    }

    std::array<std::vector<std::size_t>, 4> wall_index;
    for (auto side : sides) {
        wall_index[static_cast<std::size_t>(side)].assign(g.length(side), no_face);
    }
    for (std::size_t id = 0; id < plan.patches.size(); ++id) {
        const auto& patch = plan.patches[id];
        const auto x = normal_x(patch.side);
        const auto area = (x ? g.dy() : g.dx()) * g.depth;
        const auto distance = (x ? g.dx() : g.dy()) / 2;
        for (auto offset = patch.begin; offset < patch.end; ++offset) {
            const auto cell = wall_cell(g, patch.side, offset);
            const auto& z = plan.zones[plan.cell_zones[cell]];
            WallFace face;
            face.cell = cell;
            face.patch = id;
            face.area = area;
            if (!mesh.rotated) {
                const auto k = x ? z.kx : z.ky;
                face.conduction = area * k / distance;
            } else {
                const auto& t = tensors[cell];
                const auto k = x ? t.kxx : t.kyy;
                face.conduction = area * k / distance;
            }
            wall_index[static_cast<std::size_t>(patch.side)][offset] = mesh.walls.size();
            mesh.walls.push_back(face);
        }
    }

    // One tangential cross-diffusion coupling per boundary grid corner shared
    // by two wall cells. Storing each corner once (not once per face) prevents
    // double counting and keeps the operator symmetric. The quarter-face
    // conductance d*kxy/4 mirrors the two quarter contributions that sum to
    // d*kxy/2 at an interior corner. Domain-end corners touching a single cell
    // are omitted, which is the natural zero-normal-flux boundary treatment.
    if (mesh.rotated) {
        mesh.wall_cross.reserve(2 * (g.nx - 1) + 2 * (g.ny - 1));
        const auto add_wall_corner = [&](Side side, std::size_t corner,
                                         std::size_t cell_lo, std::size_t cell_hi) {
            const auto x = normal_x(side);
            const double sign = (side == Side::west || side == Side::south) ? 1.0 : -1.0;
            const double kappa = x
                ? corner_kxy(plan, tensors, side == Side::west ? 0 : g.nx, corner)
                : corner_kxy(plan, tensors, corner, side == Side::south ? 0 : g.ny);
            const auto& indices = wall_index[static_cast<std::size_t>(side)];
            WallCross link;
            link.cell_a = cell_lo;
            link.cell_b = cell_hi;
            link.patch_a = mesh.walls[indices[corner - 1]].patch;
            link.patch_b = mesh.walls[indices[corner]].patch;
            link.conductance = sign * g.depth * kappa / 4.0;
            mesh.wall_cross.push_back(link);
        };
        for (std::size_t corner = 1; corner < g.ny; ++corner) {
            add_wall_corner(Side::west, corner,
                            wall_cell(g, Side::west, corner - 1), wall_cell(g, Side::west, corner));
            add_wall_corner(Side::east, corner,
                            wall_cell(g, Side::east, corner - 1), wall_cell(g, Side::east, corner));
        }
        for (std::size_t corner = 1; corner < g.nx; ++corner) {
            add_wall_corner(Side::south, corner,
                            wall_cell(g, Side::south, corner - 1), wall_cell(g, Side::south, corner));
            add_wall_corner(Side::north, corner,
                            wall_cell(g, Side::north, corner - 1), wall_cell(g, Side::north, corner));
        }
    }
    return mesh;
}

std::vector<double> initial_field(const Plan& plan) {
    std::vector<double> field;
    field.reserve(plan.grid.size());
    for (auto zone : plan.cell_zones) {
        field.push_back(plan.zones[zone].initial);
    }
    return field;
}

double WallLaw::incoming(double cell_temperature) const noexcept {
    return drive + conductance * (temperature - cell_temperature);
}

Loads build_loads(const Plan& plan, const Mesh& mesh, std::size_t phase) {
    const auto& duty = plan.phases.at(phase);
    Loads loads;
    loads.source_watts.reserve(plan.grid.size());
    loads.wall_laws.reserve(mesh.walls.size());
    for (auto zone : plan.cell_zones) {
        loads.source_watts.push_back(duty.sources[zone] * plan.grid.volume());
    }
    for (const auto& face : mesh.walls) {
        loads.wall_laws.push_back(wall_law(face, duty.boundaries[face.patch]));
    }
    if (mesh.rotated) {
        loads.wall_cross.reserve(mesh.wall_cross.size());
        // A boundary corner coupling is active only when both wall faces it
        // joins impose a temperature law (Dirichlet or convection). Where a
        // temperature face meets an insulated/flux face, the coupling is
        // dropped entirely, preserving symmetry and guaranteeing the sealed
        // face reports exactly zero net normal transfer.
        for (const auto& link : mesh.wall_cross) {
            const auto bc_a = duty.boundaries[link.patch_a];
            const auto bc_b = duty.boundaries[link.patch_b];
            if (cross_active(bc_a) && cross_active(bc_b)) {
                loads.wall_cross.push_back(link);
            }
        }
    }
    return loads;
}

}
