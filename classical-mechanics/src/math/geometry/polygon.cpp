#include <algorithm>
#include <limits>

#include <mechanics/math/geometry/polygon.hpp>

namespace mechanics::math {

PolygonBounds bounds(const Polygon &polygon) {
    if (polygon.empty())
        return {};
    PolygonBounds result{polygon.front().x, polygon.front().x, polygon.front().y,
                         polygon.front().y};

    for (const auto vertex : polygon) {
        result.xmin = std::min(result.xmin, vertex.x);
        result.xmax = std::max(result.xmax, vertex.x);
        result.ymin = std::min(result.ymin, vertex.y);
        result.ymax = std::max(result.ymax, vertex.y);
    }

    return result;
}


namespace {

long double side(Vec3 a, Vec3 b, Vec3 point) {
    if ((point.x == a.x && point.y == a.y) || (point.x == b.x && point.y == b.y))
        return 0;
    const long double forward =
        (static_cast<long double>(b.x) - a.x) * (static_cast<long double>(point.y) - a.y);
    const long double reverse =
        (static_cast<long double>(b.y) - a.y) * (static_cast<long double>(point.x) - a.x);
    constexpr double half_plane_relative_roundoff = 64 * std::numeric_limits<double>::epsilon();
    const long double roundoff =
        half_plane_relative_roundoff * norm(b - a) * std::max({norm(a), norm(b), norm(point)});
    return std::abs(forward - reverse) <= roundoff ? 0 : forward - reverse;
}


}


Polygon keep_left_of(const Polygon &polygon, Edge edge) {
    Polygon result;
    if (polygon.empty())
        return result;
    constexpr double vertex_relative_roundoff = 64 * std::numeric_limits<double>::epsilon();
    const double vertex_roundoff =
        vertex_relative_roundoff * std::max(norm(edge.start), norm(edge.end));
    auto append = [&](Vec3 point) {
        if (result.empty() || norm(result.back() - point) > vertex_roundoff)
            result.push_back(point);
    };
    auto previous = polygon.back();
    auto previous_side = side(edge.start, edge.end, previous);

    for (auto current : polygon) {
        auto current_side = side(edge.start, edge.end, current);
        if ((current_side >= 0) != (previous_side >= 0)) {
            const long double fraction = previous_side / (previous_side - current_side);
            append({double(previous.x + fraction * (current.x - previous.x)),
                    double(previous.y + fraction * (current.y - previous.y)), 0});
        }
        if (current_side >= 0)
            append(current);
        previous = current;
        previous_side = current_side;
    }

    if (result.size() > 1 && norm(result.front() - result.back()) <= vertex_roundoff)
        result.pop_back();
    return result;
}


double area(const Polygon &polygon) {
    long double sum = 0;
    if (polygon.size() < 3)
        return 0;
    const auto origin = polygon.front();
    for (std::size_t i = 1; i + 1 < polygon.size(); ++i)
        sum += side(origin, polygon[i], polygon[i + 1]);
    const auto box = bounds(polygon);
    constexpr double polygon_area_relative_roundoff = 64 * std::numeric_limits<double>::epsilon();
    const double roundoff =
        polygon_area_relative_roundoff * (box.xmax - box.xmin) * (box.ymax - box.ymin);
    return std::abs(sum / 2) <= roundoff ? 0 : sum / 2;
}


Polygon keep_right_of(const Polygon &polygon, Edge edge) {
    return keep_left_of(polygon, {edge.end, edge.start});
}


}
