#include <algorithm>
#include <functional>
#include <limits>
#include <numbers>

#include <mechanics/presentation/mesh.hpp>

namespace mechanics::presentation {

namespace {

constexpr double pi = std::numbers::pi;
constexpr double minimum_triangle_normal_magnitude = 1e-16; // m^2
constexpr double opposite_normal_z_threshold = -.999999;    // dimensionless
constexpr double texture_coordinates_per_metre = 20;
constexpr double distinct_bore_angle_tolerance = 1e-12;  // rad
constexpr double minimum_boundary_ray_component = 1e-14; // dimensionless
constexpr double bore_vertex_distance_tolerance = 1e-7;  // m, float vertex storage


Vec3 polar(double r, double a, double z) {
    return {r * std::cos(a), r * std::sin(a), z};
}


void triangle(Mesh &m, Vec3 a, Vec3 b, Vec3 c) {
    auto n = math::cross(b - a, c - a);
    double length = math::norm(n);

    if (length < minimum_triangle_normal_magnitude)
        return;
    n = n / length;
    Quaternion q;

    if (n.z < opposite_normal_z_threshold)
        q = {0, 1, 0, 0};
    else {
        double w = std::sqrt((1 + n.z) / 2);
        q = {w, -n.y / (2 * w), n.x / (2 * w), 0};
    }
    auto base = static_cast<std::uint32_t>(m.vertices.size());

    for (auto p : {a, b, c}) {
        m.vertices.push_back({{float(p.x), float(p.y), float(p.z)},
                              {float(q.x), float(q.y), float(q.z), float(q.w)},
                              {float(p.x * texture_coordinates_per_metre),
                               float(p.y * texture_coordinates_per_metre)}});
        m.indices.push_back(base++);
    }
}


void quad(Mesh &m, Vec3 a, Vec3 b, Vec3 c, Vec3 d) {
    triangle(m, a, b, c);
    triangle(m, a, c, d);
}


void bounds(Mesh &m) {
    const auto inf = std::numeric_limits<double>::infinity();
    m.minimum = {inf, inf, inf};
    m.maximum = {-inf, -inf, -inf};

    for (const auto &v : m.vertices)
        for (int k = 0; k < 3; ++k) {
            m.minimum[k] = std::min(m.minimum[k], double(v.position[k]));
            m.maximum[k] = std::max(m.maximum[k], double(v.position[k]));
        }
}


void annulus(Mesh &mesh, const std::vector<std::pair<double, double>> &edge, double inner,
             double depth, double bevel) {
    for (std::size_t i = 0; i < edge.size(); ++i) {
        auto [r, a] = edge[i];
        auto [s, b] = edge[(i + 1) % edge.size()];
        const double z = depth / 2;
        Vec3 lo = polar(r, a, -z + bevel), hi = polar(r, a, z - bevel);
        Vec3 lo2 = polar(s, b, -z + bevel), hi2 = polar(s, b, z - bevel);
        auto top = polar(r - bevel, a, z), top2 = polar(s - bevel, b, z);
        auto bottom = polar(r - bevel, a, -z), bottom2 = polar(s - bevel, b, -z);
        auto it = polar(inner + bevel, a, z), it2 = polar(inner + bevel, b, z);
        auto ib = polar(inner + bevel, a, -z), ib2 = polar(inner + bevel, b, -z);
        quad(mesh, it, top, top2, it2);
        quad(mesh, ib2, bottom2, bottom, ib);
        quad(mesh, lo, lo2, hi2, hi);
        quad(mesh, hi, hi2, top2, top);
        quad(mesh, bottom, bottom2, lo2, lo);
        auto il = polar(inner, a, -z + bevel), il2 = polar(inner, b, -z + bevel);
        auto ih = polar(inner, a, z - bevel), ih2 = polar(inner, b, z - bevel);
        quad(mesh, il2, il, ih, ih2);
        quad(mesh, ih2, ih, it, it2);
        quad(mesh, ib, il, il2, ib2);
    }
}


void append(Mesh &m, const Mesh &part, double angle, Vec3 offset = {}) {
    auto rotation = Quaternion::axis_angle({0, 0, 1}, angle);

    for (std::size_t i = 0; i < part.indices.size(); i += 3) {
        auto point = [&](std::size_t j) {
            const auto &v = part.vertices[part.indices[i + j]].position;

            return rotation.rotate({v[0], v[1], v[2]}) + offset;
        };
        triangle(m, point(0), point(1), point(2));
    }
}


}


Mesh box_mesh(Vec3 d) {
    Mesh m;
    auto p = [&](int x, int y, int z) {
        return Vec3{d.x * x / 2, d.y * y / 2, d.z * z / 2};
    };
    quad(m, p(-1, -1, 1), p(1, -1, 1), p(1, 1, 1), p(-1, 1, 1));
    quad(m, p(1, -1, -1), p(-1, -1, -1), p(-1, 1, -1), p(1, 1, -1));
    quad(m, p(1, -1, 1), p(1, -1, -1), p(1, 1, -1), p(1, 1, 1));
    quad(m, p(-1, -1, -1), p(-1, -1, 1), p(-1, 1, 1), p(-1, 1, -1));
    quad(m, p(-1, 1, 1), p(1, 1, 1), p(1, 1, -1), p(-1, 1, -1));
    quad(m, p(-1, -1, -1), p(1, -1, -1), p(1, -1, 1), p(-1, -1, 1));
    bounds(m);

    return m;
}


Mesh cylinder_mesh(double radius, double depth) {
    Mesh m;
    const int N = 64;

    for (int i = 0; i < N; ++i) {
        double a = 2 * pi * i / N, b = 2 * pi * (i + 1) / N;
        auto hi = polar(radius, a, depth / 2), hi2 = polar(radius, b, depth / 2);
        auto lo = polar(radius, a, -depth / 2), lo2 = polar(radius, b, -depth / 2);
        triangle(m, {0, 0, depth / 2}, hi, hi2);
        triangle(m, {0, 0, -depth / 2}, lo2, lo);
        quad(m, lo, lo2, hi2, hi);
    }
    bounds(m);

    return m;
}


Mesh ring_mesh(double inner, double outer, double depth) {
    Mesh m;
    std::vector<std::pair<double, double>> edge;

    for (int k = 0; k < 256; ++k)
        edge.emplace_back(outer, 2 * pi * k / 256);
    annulus(m, edge, inner, depth, std::min(depth * .2, .00025));
    bounds(m);

    return m;
}


Mesh plate_mesh(double width, double height, double depth) {
    auto m = box_mesh({width, height, depth});

    for (auto &v : m.vertices) {
        v.uv[0] = .5f + v.position[0] / float(width) * (v.position[2] < 0 ? -1 : 1);
        v.uv[1] = .5f + v.position[1] / float(height);
    }

    return m;
}


Mesh bored_plate_mesh(double width, double height, double depth, Vec3 centre, double radius) {
    if (!math::finite(centre) || !std::isfinite(width) || !std::isfinite(height) ||
        !std::isfinite(depth) || !std::isfinite(radius) || width <= 0 || height <= 0 ||
        depth <= 0 || radius <= 0 || std::abs(centre.x) + radius >= width / 2 ||
        std::abs(centre.y) + radius >= height / 2)
        throw std::invalid_argument("bore must lie inside plate");
    Mesh m;
    // Include exact rectangle corners as well as circle samples. Each sector
    // joins the bore to the outer boundary, leaving a genuine through hole.
    std::vector<double> angles;

    for (int i = 0; i < 128; ++i)
        angles.push_back(2 * pi * i / 128);

    for (int x : {-1, 1})
        for (int y : {-1, 1}) {
            double a = std::atan2(y * height / 2 - centre.y, x * width / 2 - centre.x);
            angles.push_back(a < 0 ? a + 2 * pi : a);
        }
    std::sort(angles.begin(), angles.end());
    angles.erase(std::unique(angles.begin(), angles.end(),
                             [](double a, double b) {
                                 return std::abs(a - b) < distinct_bore_angle_tolerance;
                             }),
                 angles.end());
    auto point = [&](double a, bool inner, double z) {
        double x = std::cos(a), y = std::sin(a), distance = radius;

        if (!inner) {
            double tx = std::abs(x) < minimum_boundary_ray_component
                            ? std::numeric_limits<double>::infinity()
                            : (std::copysign(width / 2, x) - centre.x) / x;
            double ty = std::abs(y) < minimum_boundary_ray_component
                            ? std::numeric_limits<double>::infinity()
                            : (std::copysign(height / 2, y) - centre.y) / y;
            distance = std::min(tx, ty);
        }

        return Vec3{centre.x + distance * x, centre.y + distance * y, z};
    };

    for (std::size_t i = 0; i < angles.size(); ++i) {
        double a = angles[i], b = angles[(i + 1) % angles.size()], z = depth / 2;
        auto it = point(a, true, z), it2 = point(b, true, z), ot = point(a, false, z),
             ot2 = point(b, false, z);
        auto ib = point(a, true, -z), ib2 = point(b, true, -z), ob = point(a, false, -z),
             ob2 = point(b, false, -z);
        quad(m, it, ot, ot2, it2);
        quad(m, ib2, ob2, ob, ib);
        quad(m, ob, ob2, ot2, ot);
        quad(m, ib2, ib, it, it2);
    }

    for (auto &v : m.vertices) {
        v.uv[0] = .5f + v.position[0] / float(width) * (v.position[2] < 0 ? -1 : 1);
        v.uv[1] = .5f + v.position[1] / float(height);
    }
    bounds(m);

    return m;
}


Mesh perforated_plate_mesh(double width, double height, double depth,
                           const std::vector<RoundBore> &bores) {
    if (bores.empty())
        return plate_mesh(width, height, depth);

    for (const auto &b : bores) {
        if (!math::finite(b.centre) || !std::isfinite(b.radius) || b.radius <= 0 ||
            std::abs(b.centre.x) + b.radius >= width / 2 ||
            std::abs(b.centre.y) + b.radius >= height / 2)
            throw std::invalid_argument("invalid cover bore");
    }
    Mesh result;
    std::function<void(Vec3, Vec3, std::vector<RoundBore>)> partition;
    partition = [&](Vec3 low, Vec3 high, std::vector<RoundBore> holes) {
        if (holes.size() > 1) {
            // Split only where complete bores lie on either side of a plane.
            // Internal partition walls are omitted from the final surface.
            double gap = -1, cut = 0;
            int axis = -1;
            std::vector<RoundBore> ordered;

            for (int k = 0; k < 2; ++k) {
                auto sorted = holes;
                std::sort(sorted.begin(), sorted.end(),
                          [&](const RoundBore &a, const RoundBore &b) {
                              return a.centre[k] < b.centre[k];
                          });
                std::vector<double> begins(sorted.size());

                for (std::size_t i = sorted.size(); i-- > 0;)
                    begins[i] =
                        std::min(sorted[i].centre[k] - sorted[i].radius,
                                 i + 1 < sorted.size() ? begins[i + 1]
                                                       : std::numeric_limits<double>::infinity());
                double end = sorted.front().centre[k] + sorted.front().radius;

                for (std::size_t i = 1; i < sorted.size(); ++i) {
                    double begin = begins[i];

                    if (begin - end > gap) {
                        gap = begin - end;
                        cut = (begin + end) / 2;
                        axis = k;
                        ordered = sorted;
                    }
                    end = std::max(end, sorted[i].centre[k] + sorted[i].radius);
                }
            }

            if (gap <= 0)
                throw std::invalid_argument("cover bores cannot be separated");
            std::vector<RoundBore> left, right;

            for (const auto &h : ordered)
                (h.centre[axis] < cut ? left : right).push_back(h);
            auto left_high = high, right_low = low;
            left_high[axis] = right_low[axis] = cut;
            partition(low, left_high, left);
            partition(right_low, high, right);

            return;
        }
        auto shift = (low + high) / 2;
        auto dimensions = high - low;
        auto hole = holes.front();
        hole.centre = hole.centre - shift;
        auto piece = bored_plate_mesh(dimensions.x, dimensions.y, depth, hole.centre, hole.radius);

        for (std::size_t i = 0; i < piece.indices.size(); i += 3) {
            auto p = [&](int j) {
                const auto &v = piece.vertices[piece.indices[i + j]].position;

                return Vec3{v[0], v[1], v[2]};
            };
            auto a = p(0), b = p(1), c = p(2);
            auto on_bore = [&](Vec3 v) {
                v.z = 0;

                return std::abs(math::norm(v - hole.centre) - hole.radius) <
                       bore_vertex_distance_tolerance;
            };

            if ((a.z == b.z && b.z == c.z) || (on_bore(a) && on_bore(b) && on_bore(c)))
                triangle(result, a + shift, b + shift, c + shift);
        }
    };
    partition({-width / 2, -height / 2, 0}, {width / 2, height / 2, 0}, bores);
    auto outside = box_mesh({width, height, depth});

    for (std::size_t i = 0; i < outside.indices.size(); i += 3) {
        auto p = [&](int j) {
            const auto &v = outside.vertices[outside.indices[i + j]].position;

            return Vec3{v[0], v[1], v[2]};
        };
        auto a = p(0), b = p(1), c = p(2);

        if (a.z != b.z || b.z != c.z)
            triangle(result, a, b, c);
    }

    for (auto &v : result.vertices) {
        v.uv[0] = .5f + v.position[0] / float(width) * (v.position[2] < 0 ? -1 : 1);
        v.uv[1] = .5f + v.position[1] / float(height);
    }
    bounds(result);

    return result;
}


Mesh face_mesh(double width, double height, bool front) {
    Mesh m;
    Vec3 a{-width / 2, -height / 2, 0}, b{width / 2, -height / 2, 0}, c{width / 2, height / 2, 0},
        d{-width / 2, height / 2, 0};

    if (front)
        quad(m, a, b, c, d);
    else
        quad(m, b, a, d, c);

    for (auto &v : m.vertices) {
        v.uv[0] = .5f + (front ? 1 : -1) * v.position[0] / float(width);
        v.uv[1] = .5f + v.position[1] / float(height);
    }
    bounds(m);

    return m;
}


Mesh hemisphere_mesh(double radius, bool positive_z) {
    Mesh m;
    constexpr int N = 64, M = 32;
    auto p = [&](int i, int j) {
        double longitude = -pi / 2 + pi * i / N + (positive_z ? 0 : pi), latitude = pi * j / M;

        return Vec3{radius * std::sin(latitude) * std::sin(longitude), radius * std::cos(latitude),
                    radius * std::sin(latitude) * std::cos(longitude)};
    };

    for (int i = 0; i < N; ++i)
        for (int j = 0; j < M; ++j)
            quad(m, p(i, j), p(i, j + 1), p(i + 1, j + 1), p(i + 1, j));

    for (auto &v : m.vertices) {
        auto n = Vec3{v.position[0], v.position[1], v.position[2]} / radius;
        Quaternion q;

        if (n.z < opposite_normal_z_threshold)
            q = {0, 1, 0, 0};
        else {
            double w = std::sqrt((1 + n.z) / 2);
            q = {w, -n.y / (2 * w), n.x / (2 * w), 0};
        }
        v.tangent[0] = float(q.x);
        v.tangent[1] = float(q.y);
        v.tangent[2] = float(q.z);
        v.tangent[3] = float(q.w);
    }
    bounds(m);

    return m;
}


Mesh pointer_mesh(double length, double tail, double width, double tip_width, double bore) {
    Mesh m;
    constexpr double depth = .0008;
    std::vector<Vec3> outline = {{-width, -tail, 0},           {width, -tail, 0},
                                 {width * .7, 0, 0},           {tip_width, length, 0},
                                 {0, length + width * 1.2, 0}, {-tip_width, length, 0},
                                 {-width * .7, 0, 0}};

    if (bore > 0) {
        std::vector<std::pair<double, double>> edge;

        for (auto p : math::refine_bore_outline(outline))
            edge.emplace_back(math::norm(p), std::atan2(p.y, p.x));
        annulus(m, edge, bore, depth, 0);
        bounds(m);

        return m;
    }

    for (std::size_t i = 0; i < outline.size(); ++i) {
        auto a = outline[i], b = outline[(i + 1) % outline.size()];
        auto hi = a + Vec3{0, 0, depth / 2}, hi2 = b + Vec3{0, 0, depth / 2};
        auto lo = a - Vec3{0, 0, depth / 2}, lo2 = b - Vec3{0, 0, depth / 2};
        triangle(m, {0, 0, depth / 2}, hi, hi2);
        triangle(m, {0, 0, -depth / 2}, lo2, lo);
        quad(m, lo, lo2, hi2, hi);
    }
    bounds(m);

    return m;
}


Mesh gear_mesh(const Gear &g, GearAppearance appearance) {
    if (g.teeth < 6 || g.module <= 0 || g.thickness <= 0)
        throw std::invalid_argument("invalid visual gear");
    Mesh m;
    const double r = g.pitch_radius();
    const double bevel = std::min({appearance.bevel, g.thickness * .2, g.module * .2});
    std::vector<std::pair<double, double>> edge;

    for (auto p : g.outline())
        edge.emplace_back(math::norm(p), std::atan2(p.y, p.x));
    const double bore = g.bore_radius > 0 ? g.bore_radius : std::min(.0035, r * .16);
    const double inner = g.spokes ? r - 3 * g.module : bore;
    annulus(m, edge, inner, g.thickness, bevel);

    if (g.spokes) {
        std::vector<std::pair<double, double>> hub;
        const double hub_radius = std::max(.006, r * .25);

        for (int k = 0; k < 64; ++k)
            hub.emplace_back(hub_radius, 2 * pi * k / 64);
        annulus(m, hub, bore, g.thickness + 2 * g.hub_extension, bevel);

        for (unsigned k = 0; k < g.spokes; ++k) {
            double a = 2 * pi * k / g.spokes;
            double length = inner - hub_radius + .0004;
            auto spoke = box_mesh({length, std::max(.0025, r * .09), g.thickness * .78});
            append(m, spoke, a, polar(hub_radius + length / 2 - .0002, a, 0));
        }
    }
    bounds(m);

    return m;
}


}
