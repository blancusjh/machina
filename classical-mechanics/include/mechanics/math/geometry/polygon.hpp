#pragma once

#include <vector>

#include <mechanics/math/algebra/vector.hpp>

namespace mechanics::math {

using Polygon = std::vector<Vec3>;


struct PolygonBounds {
    double xmin{}, xmax{}, ymin{}, ymax{};
};


struct Edge {
    Vec3 start, end;
};


double area(const Polygon &polygon);


PolygonBounds bounds(const Polygon &polygon);


Polygon keep_left_of(const Polygon &polygon, Edge edge);


Polygon keep_right_of(const Polygon &polygon, Edge edge);

}
