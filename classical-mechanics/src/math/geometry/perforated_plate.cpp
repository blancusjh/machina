#include <algorithm>
#include <functional>
#include <numbers>
#include <stdexcept>

#include <mechanics/math/geometry/perforated_plate.hpp>

namespace mechanics::math {

namespace {

constexpr double distinct_bore_angle_tolerance = 1e-12;   // rad
constexpr double minimum_boundary_ray_component = 1e-14;  // dimensionless
constexpr double unbounded_boundary_ray_distance = 1e100; // m

}


math::RegionShape solid_perforated_plate(double width, double height, double depth,
                                         const std::vector<RoundBore> &holes) {
    std::vector<math::ConvexPrism> pieces;
    std::function<void(Vec3, Vec3, std::vector<RoundBore>)> partition;
    partition = [&](Vec3 low, Vec3 high, std::vector<RoundBore> bores) {
        if (bores.size() > 1) {
            for (int axis = 0; axis < 2; ++axis) {
                auto sorted = bores;
                std::sort(sorted.begin(), sorted.end(), [&](const auto &a, const auto &b) {
                    return a.centre[axis] < b.centre[axis];
                });

                for (std::size_t i = 1; i < sorted.size(); ++i) {
                    double left = low[axis], right = high[axis];

                    for (std::size_t j = 0; j < i; ++j)
                        left = std::max(left, sorted[j].centre[axis] + sorted[j].radius);

                    for (std::size_t j = i; j < sorted.size(); ++j)
                        right = std::min(right, sorted[j].centre[axis] - sorted[j].radius);

                    if (right > left) {
                        auto l = high, r = low;
                        l[axis] = r[axis] = (left + right) / 2;
                        partition(low, l, {sorted.begin(), sorted.begin() + i});
                        partition(r, high, {sorted.begin() + i, sorted.end()});

                        return;
                    }
                }
            }
            throw std::invalid_argument("overlapping or inseparable solid bores");
        }

        if (bores.empty()) {
            pieces.push_back(
                {{{low.x, low.y, 0}, {high.x, low.y, 0}, {high.x, high.y, 0}, {low.x, high.y, 0}},
                 -depth / 2,
                 depth / 2});

            return;
        }
        const auto &hole = bores.front();

        if (hole.radius <= 0 || hole.centre.x - hole.radius <= low.x ||
            hole.centre.x + hole.radius >= high.x || hole.centre.y - hole.radius <= low.y ||
            hole.centre.y + hole.radius >= high.y)
            throw std::invalid_argument("solid bore outside plate");
        std::vector<double> angles;

        for (unsigned i = 0; i < default_bore_facets; ++i)
            angles.push_back(2 * std::numbers::pi * i / default_bore_facets);

        for (double x : {low.x, high.x})
            for (double y : {low.y, high.y}) {
                double a = std::atan2(y - hole.centre.y, x - hole.centre.x);
                angles.push_back(a < 0 ? a + 2 * std::numbers::pi : a);
            }
        std::sort(angles.begin(), angles.end());
        angles.erase(std::unique(angles.begin(), angles.end(),
                                 [](double a, double b) {
                                     return std::abs(a - b) < distinct_bore_angle_tolerance;
                                 }),
                     angles.end());
        auto point = [&](double angle, bool inner) {
            double x = std::cos(angle), y = std::sin(angle), r = hole.radius;

            if (!inner) {
                double tx = std::abs(x) < minimum_boundary_ray_component
                                ? unbounded_boundary_ray_distance
                                : ((x > 0 ? high.x : low.x) - hole.centre.x) / x;
                double ty = std::abs(y) < minimum_boundary_ray_component
                                ? unbounded_boundary_ray_distance
                                : ((y > 0 ? high.y : low.y) - hole.centre.y) / y;
                r = std::min(tx, ty);
            }

            return Vec3{hole.centre.x + r * x, hole.centre.y + r * y, 0};
        };

        for (std::size_t i = 0; i < angles.size(); ++i) {
            double a = angles[i], b = angles[(i + 1) % angles.size()];
            auto u = point(a, true), v = point(b, true), x = point(a, false), y = point(b, false);
            pieces.push_back({{u, x, y}, -depth / 2, depth / 2});
            pieces.push_back({{u, y, v}, -depth / 2, depth / 2});
        }
    };
    partition({-width / 2, -height / 2, 0}, {width / 2, height / 2, 0}, holes);

    return std::make_shared<math::Region>(std::move(pieces));
}

}
