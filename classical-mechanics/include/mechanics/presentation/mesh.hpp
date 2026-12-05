#pragma once

#include <array>
#include <cstdint>

#include <mechanics/gears/assembly.hpp>

namespace mechanics::presentation {

struct Vertex {
    std::array<float, 3> position;
    std::array<float, 4> tangent;
    std::array<float, 2> uv;
};


struct Mesh {
    std::vector<Vertex> vertices;
    std::vector<std::uint32_t> indices;
    Vec3 minimum, maximum;
};


struct GearAppearance {
    double bevel{.00035};
};


using mechanics::RoundBore;
Mesh gear_mesh(const Gear &, GearAppearance = {});


Mesh cylinder_mesh(double radius, double depth);


Mesh ring_mesh(double inner, double outer, double depth);


Mesh plate_mesh(double width, double height, double depth);


Mesh bored_plate_mesh(double width, double height, double depth, Vec3 bore_centre,
                      double bore_radius);


Mesh perforated_plate_mesh(double width, double height, double depth,
                           const std::vector<RoundBore> &);


Mesh face_mesh(double width, double height, bool front);


Mesh hemisphere_mesh(double radius, bool positive_z);


Mesh pointer_mesh(double length, double tail, double half_width, double tip_half_width,
                  double bore = 0);


Mesh box_mesh(Vec3 dimensions);


}
