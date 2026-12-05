#include <algorithm>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

#include <antikythera/antikythera.hpp>
#include <antikythera/assembly_geometry.hpp>
#include <mechanics/presentation/mesh.hpp>

using namespace mechanics;
using namespace mechanics::presentation;


namespace {

void check(bool condition, const char *message) {
    if (!condition)
        throw std::runtime_error(message);
}


double segment_distance(Vec3 p, Vec3 a, Vec3 b) {
    p.z = a.z = b.z = 0;
    auto edge = b - a;
    double t = std::clamp(math::dot(p - a, edge) / math::dot(edge, edge), 0., 1.);

    return math::norm(p - a - t * edge);
}


double triangle_distance(Vec3 p, Vec3 a, Vec3 b, Vec3 c) {
    p.z = a.z = b.z = c.z = 0;
    double s0 = math::cross(b - a, p - a).z, s1 = math::cross(c - b, p - b).z,
           s2 = math::cross(a - c, p - c).z;

    if ((s0 >= 0 && s1 >= 0 && s2 >= 0) || (s0 <= 0 && s1 <= 0 && s2 <= 0))
        return 0;

    return std::min(
        {segment_distance(p, a, b), segment_distance(p, b, c), segment_distance(p, c, a)});
}


void inspect(Vec3 centre) {
    constexpr double width = .10, height = .330, depth = .008, radius = .0021, shaft_radius = .0016;
    auto mesh = bored_plate_mesh(width, height, depth, centre, radius);
    auto point = [&](std::size_t i) {
        const auto &p = mesh.vertices[mesh.indices[i]].position;

        return Vec3{p[0], p[1], p[2]};
    };
    double volume = 0, clearance = 1;

    for (std::size_t i = 0; i < mesh.indices.size(); i += 3) {
        auto a = point(i), b = point(i + 1), c = point(i + 2);
        volume += math::dot(a, math::cross(b, c)) / 6;

        if (a.z == b.z && b.z == c.z)
            clearance = std::min(clearance, triangle_distance(centre, a, b, c));
    }
    // Positive closed volume checks winding; the missing cylinder checks that
    // this is an opening in the surface rather than a dark mark on a solid cap.
    double expected = (width * height - std::numbers::pi * radius * radius) * depth;
    check(std::abs(volume - expected) < 1e-10, "bored plate volume or winding");
    check(clearance >= radius * std::cos(std::numbers::pi / 128) - 2e-8, "cap bridges the bore");
    check(clearance - shaft_radius > .00049, "shaft has insufficient bore clearance");
}


void inspect_assembly() {
    Antikythera train;
    auto shafts = shaft_geometry(train);

    for (const auto &attachment : train.pointers)
        check(pointer_plane(train, attachment.body) == attachment.axial_position,
              "presentation must read the physical pointer position");


    for (const auto &gear : train.gears) {
        auto physical = gear.solid_shape();
        auto mesh = gear_mesh(gear, {.00035});

        for (const auto &vertex : mesh.vertices)
            for (int axis = 0; axis < 3; ++axis)
                check(vertex.position[axis] >= physical->minimum()[axis] - 2e-8 &&
                          vertex.position[axis] <= physical->maximum()[axis] + 2e-8,
                      "rendered wheel extends outside the bounds of its physical volume");
    }

    for (const auto &[shaft_id, s] : shafts) {
        bool pointer = std::any_of(train.dials.begin(), train.dials.end(), [&](const Dial &d) {
            return d.body == s.body && d.name != "carrier";
        });

        if (!pointer)
            check(s.lower > -.043 && s.upper < .043, "internal shaft reaches a cover");

        for (const auto &g : train.gears)
            if (g.body == s.body)
                check(s.lower <= g.centre.z - g.thickness / 2 &&
                          s.upper >= g.centre.z + g.thickness / 2,
                      "shaft misses a wheel");
    }

    for (const auto &[a_id, a] : shafts)
        for (const auto &[b_id, b] : shafts) {
            if (a.radius <= b.radius || train.mounts.at(a.body).carrier != 0 ||
                train.mounts.at(b.body).carrier != 0)
                continue;

            if (math::norm(train.mounts.at(a.body).centre - train.mounts.at(b.body).centre) <
                    1e-8 &&
                std::max(a.lower, b.lower) < std::min(a.upper, b.upper))
                check(a.inner_radius > b.radius, "coaxial rotors intersect");
        }

    for (bool front : {true, false}) {
        auto holes = cover_bores(train, shafts, front);
        check(holes.size() == (front ? 1u : 5u), "unexpected pointer outlets");
        auto mesh = perforated_plate_mesh(.184, .314, .002, holes);
        double volume = 0;
        auto p = [&](std::size_t i) {
            const auto &v = mesh.vertices[mesh.indices[i]].position;

            return Vec3{v[0], v[1], v[2]};
        };

        for (std::size_t i = 0; i < mesh.indices.size(); i += 3) {
            auto a = p(i), b = p(i + 1), c = p(i + 2);
            volume += math::dot(a, math::cross(b, c)) / 6;

            if (a.z == b.z && b.z == c.z)
                for (const auto &h : holes)
                    check(triangle_distance(h.centre, a, b, c) >=
                              h.radius * std::cos(std::numbers::pi / 128) - 2e-8,
                          "cover closes a pointer outlet");
        }
        double area = .184 * .314;

        for (const auto &h : holes)
            area -= std::numbers::pi * h.radius * h.radius;
        check(std::abs(volume - area * .002) < 1e-10, "perforated cover volume or winding");
    }
}


}


int main() {
    try {
        inspect({-.0212, -.03944, 0});
        inspect({.025, .10, 0});
        inspect({0, 0, 0});
        bool rejected = false;
        try {
            bored_plate_mesh(.10, .330, .008, {.049, 0, 0}, .0021);
        } catch (const std::invalid_argument &) {
            rejected = true;
        }
        check(rejected, "bore outside wall accepted");
        inspect_assembly();
        std::cout << "PASS through-bores, shaft-to-cover clearance and coaxial tubes\n";

        return 0;
    } catch (const std::exception &e) {
        std::cerr << "FAIL " << e.what() << '\n';

        return 1;
    }
}
