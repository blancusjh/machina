#include <algorithm>
#include <limits>
#include <numbers>
#include <stdexcept>

#include <mechanics/math/geometry/region.hpp>

namespace mechanics::math {

namespace {

constexpr double minimum_prism_edge_length = 1e-15;           // m
constexpr double convexity_area_roundoff = 1e-18;             // m^2
constexpr double minimum_prism_twice_area = 1e-20;            // m^2
constexpr double minimum_annulus_triangle_twice_area = 1e-20; // m^2
constexpr double bore_radial_roundoff = 1e-15;                // m
constexpr double bore_angle_roundoff = 1e-12;                 // rad
constexpr unsigned minimum_ring_facets = 8;
constexpr unsigned maximum_ring_facets = 4096;

}


Region::Region(std::vector<ConvexPrism> pieces) : pieces_(std::move(pieces)) {
    if (pieces_.empty())
        throw std::invalid_argument("empty solid geometry");
    double inf = std::numeric_limits<double>::infinity();
    minimum_ = {inf, inf, inf};
    maximum_ = {-inf, -inf, -inf};
    radial_minimum_ = inf;

    for (const auto &p : pieces_) {
        if (p.polygon.size() < 3 || !std::isfinite(p.lower) || !std::isfinite(p.upper) ||
            p.lower >= p.upper)
            throw std::invalid_argument("invalid solid prism");
        double area = 0, radial = inf;
        bool contains_origin = true;

        for (std::size_t i = 0; i < p.polygon.size(); ++i) {
            const auto a = p.polygon[i], b = p.polygon[(i + 1) % p.polygon.size()],
                       c = p.polygon[(i + 2) % p.polygon.size()];

            if (!math::finite(a) || a.z != 0 || math::norm(b - a) < minimum_prism_edge_length ||
                math::cross(b - a, c - b).z < -convexity_area_roundoff)
                throw std::invalid_argument("solid prism must be convex and counterclockwise");

            for (std::size_t vertex = 0; vertex < p.polygon.size(); ++vertex) {
                // Endpoints lie on this edge; do not test a rounded cross(v, v).
                if (vertex == i || vertex == (i + 1) % p.polygon.size())
                    continue;
                if (math::cross(b - a, p.polygon[vertex] - a).z < -convexity_area_roundoff)
                    throw std::invalid_argument("solid prism boundary must be simple and convex");
            }
            area += math::cross(a, b).z;
            radial_maximum_ = std::max(radial_maximum_, math::norm(a));
            auto edge = b - a;
            double fraction = std::clamp(-math::dot(a, edge) / math::dot(edge, edge), 0., 1.);
            radial = std::min(radial, math::norm(a + fraction * edge));

            if (math::cross(edge, -1 * a).z < 0)
                contains_origin = false;
            radius_ = std::max(radius_, std::sqrt(math::dot(a, a) +
                                                  std::max(p.lower * p.lower, p.upper * p.upper)));

            for (int k = 0; k < 2; ++k) {
                minimum_[k] = std::min(minimum_[k], a[k]);
                maximum_[k] = std::max(maximum_[k], a[k]);
            }
        }

        if (area <= minimum_prism_twice_area)
            throw std::invalid_argument("degenerate solid prism");
        radial_minimum_ = std::min(radial_minimum_, contains_origin ? 0 : radial);
        minimum_.z = std::min(minimum_.z, p.lower);
        maximum_.z = std::max(maximum_.z, p.upper);
    }

    const bool placed = std::any_of(pieces_.begin(), pieces_.end(), [](const auto &prism) {
        return prism.position.x != 0 || prism.position.y != 0 || prism.position.z != 0 ||
               prism.orientation.w != 1 || prism.orientation.x != 0 || prism.orientation.y != 0 ||
               prism.orientation.z != 0;
    });
    if (placed) {
        minimum_ = {inf, inf, inf};
        maximum_ = {-inf, -inf, -inf};
        radius_ = radial_maximum_ = 0;
        radial_minimum_ = 0; // conservative bound for differently oriented prism axes
        constexpr double orientation_roundoff = 64 * std::numeric_limits<double>::epsilon();
        for (const auto &prism : pieces_) {
            if (!math::finite(prism.position) || !std::isfinite(prism.orientation.squared_norm()) ||
                std::abs(prism.orientation.squared_norm() - 1) > orientation_roundoff)
                throw std::invalid_argument("a placed prism requires a finite unit orientation");
            for (auto vertex : prism.polygon)
                for (double height : {prism.lower, prism.upper}) {
                    vertex.z = height;
                    const auto point = prism.position + prism.orientation.rotate(vertex);
                    for (std::size_t axis = 0; axis < 3; ++axis) {
                        minimum_[axis] = std::min(minimum_[axis], point[axis]);
                        maximum_[axis] = std::max(maximum_[axis], point[axis]);
                    }
                    radius_ = std::max(radius_, math::norm(point));
                    radial_maximum_ = std::max(radial_maximum_, std::hypot(point.x, point.y));
                }
        }
    }

    if (!std::isfinite(radius_))
        throw std::invalid_argument("unrepresentable solid dimensions");
}


Region Region::placed(Vec3 position, Quaternion orientation) const {
    constexpr double orientation_roundoff = 64 * std::numeric_limits<double>::epsilon();
    if (!math::finite(position) || !std::isfinite(orientation.squared_norm()) ||
        std::abs(orientation.squared_norm() - 1) > orientation_roundoff)
        throw std::invalid_argument("region placement requires a finite unit orientation");
    auto pieces = pieces_;
    for (auto &prism : pieces) {
        prism.position = position + orientation.rotate(prism.position);
        prism.orientation = (orientation * prism.orientation).normalized();
    }
    return Region{std::move(pieces)};
}


RegionShape solid_box(Vec3 d) {
    if (!math::finite(d) || d.x <= 0 || d.y <= 0 || d.z <= 0)
        throw std::invalid_argument("invalid solid box");

    return std::make_shared<Region>(std::vector<ConvexPrism>{{{{-d.x / 2, -d.y / 2, 0},
                                                               {d.x / 2, -d.y / 2, 0},
                                                               {d.x / 2, d.y / 2, 0},
                                                               {-d.x / 2, d.y / 2, 0}},
                                                              -d.z / 2,
                                                              d.z / 2}});
}


std::vector<Vec3> refine_bore_outline(const std::vector<Vec3> &edge, unsigned facets) {
    if (facets < minimum_ring_facets || edge.size() < 3)
        throw std::invalid_argument("invalid bore outline");
    std::vector<Vec3> result;

    for (std::size_t i = 0; i < edge.size(); ++i) {
        auto a = edge[i], b = edge[(i + 1) % edge.size()];
        double start = std::atan2(a.y, a.x);
        double change = std::atan2(math::cross(a, b).z, math::dot(a, b));

        if (change < 0 && change > -bore_angle_roundoff)
            change = 0;

        if (change < 0 || change >= std::numbers::pi)
            throw std::invalid_argument("outline is not radial about its bore");
        unsigned count =
            std::max(1u, unsigned(std::ceil(change * facets / (2 * std::numbers::pi))));
        result.push_back(a);

        for (unsigned j = 1; j < count; ++j) {
            double angle = start + change * j / count;
            Vec3 ray{std::cos(angle), std::sin(angle), 0};
            double radius = math::cross(a, b).z / math::cross(ray, b - a).z;
            result.push_back(radius * ray);
        }
    }

    return result;
}


RegionShape solid_annulus(const std::vector<Vec3> &outline, double inner, double depth) {
    auto edge = inner > 0 ? refine_bore_outline(outline) : outline;

    if (edge.size() < 3 || !std::isfinite(inner) || inner < 0 || !std::isfinite(depth) ||
        depth <= 0)
        throw std::invalid_argument("invalid solid annulus");
    std::vector<ConvexPrism> pieces;

    for (std::size_t i = 0; i < edge.size(); ++i) {
        auto a = edge[i], b = edge[(i + 1) % edge.size()];

        if (math::norm(a) + bore_radial_roundoff < inner ||
            math::norm(b) + bore_radial_roundoff < inner)
            throw std::invalid_argument("bore outside solid outline");
        auto u = inner * a / math::norm(a), v = inner * b / math::norm(b);

        if (math::cross(a - u, b - u).z > minimum_annulus_triangle_twice_area)
            pieces.push_back({{u, a, b}, -depth / 2, depth / 2});

        if (inner > 0 && math::cross(b - u, v - u).z > minimum_annulus_triangle_twice_area)
            pieces.push_back({{u, b, v}, -depth / 2, depth / 2});
    }

    return std::make_shared<Region>(std::move(pieces));
}


RegionShape solid_ring(double inner, double outer, double depth, unsigned segments) {
    if (!std::isfinite(outer) || outer <= inner || segments < minimum_ring_facets ||
        segments > maximum_ring_facets)
        throw std::invalid_argument("invalid solid ring");
    std::vector<Vec3> edge;

    for (unsigned i = 0; i < segments; ++i) {
        double a = 2 * std::numbers::pi * i / segments,
               r = outer / std::cos(std::numbers::pi / segments);
        edge.push_back({r * std::cos(a), r * std::sin(a), 0});
    }

    return solid_annulus(edge, inner, depth);
}


}
