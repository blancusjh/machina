#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>

#include <mechanics/math/geometry/moments.hpp>
#include <mechanics/math/geometry/prism_union.hpp>

namespace mechanics::math {

namespace {

// Divergence theorem on a prism reduces to boundary sums on its polygon and
// polynomial antiderivatives along its extrusion axis.
VolumeMoments moments(const ConvexPrism &prism) {
    long double a = 0, x = 0, y = 0, xx = 0, xy = 0, yy = 0;
    for (std::size_t edge = 0; edge < prism.polygon.size(); ++edge) {
        const auto p = prism.polygon[edge], q = prism.polygon[(edge + 1) % prism.polygon.size()];
        const long double px = p.x, py = p.y, qx = q.x, qy = q.y;
        const long double determinant = px * qy - qx * py;
        a += determinant / 2;
        x += (px + qx) * determinant / 6;
        y += (py + qy) * determinant / 6;
        xx += (px * px + px * qx + qx * qx) * determinant / 12;
        yy += (py * py + py * qy + qy * qy) * determinant / 12;
        xy += (2 * px * py + px * qy + qx * py + 2 * qx * qy) * determinant / 24;
    }
    const long double lower = prism.lower, upper = prism.upper;
    const long double h = upper - lower;
    const long double z = h * (upper + lower) / 2;
    const long double zz = h * (upper * upper + upper * lower + lower * lower) / 3;
    return {double(a * h),
            {double(x * h), double(y * h), double(a * z)},
            {{double(xx * h), double(xy * h), double(x * z), double(xy * h), double(yy * h),
              double(y * z), double(x * z), double(y * z), double(a * zz)}}};
}


using Face = std::vector<Vec3>;


struct Plane {
    Vec3 normal;
    double distance{};
};


struct Polyhedron {
    std::vector<Face> faces;
    Vec3 minimum, maximum;
};


Polyhedron bounded(std::vector<Face> faces) {
    const double infinity = std::numeric_limits<double>::infinity();
    Polyhedron result{
        std::move(faces), {infinity, infinity, infinity}, {-infinity, -infinity, -infinity}};
    for (const auto &face : result.faces)
        for (const auto vertex : face)
            for (std::size_t axis = 0; axis < 3; ++axis) {
                result.minimum[axis] = std::min(result.minimum[axis], vertex[axis]);
                result.maximum[axis] = std::max(result.maximum[axis], vertex[axis]);
            }
    return result;
}


Polyhedron polyhedron(const ConvexPrism &prism) {
    Face lower, upper;
    for (auto vertex : prism.polygon) {
        vertex.z = prism.lower;
        lower.push_back(prism.position + prism.orientation.rotate(vertex));
        vertex.z = prism.upper;
        upper.push_back(prism.position + prism.orientation.rotate(vertex));
    }
    std::vector<Face> faces;
    faces.emplace_back(lower.rbegin(), lower.rend());
    faces.push_back(upper);
    for (std::size_t i = 0; i < lower.size(); ++i) {
        const auto j = (i + 1) % lower.size();
        faces.push_back({lower[i], lower[j], upper[j], upper[i]});
    }
    return bounded(std::move(faces));
}


std::vector<Plane> planes(const Polyhedron &polyhedron) {
    std::vector<Plane> result;
    for (const auto &face : polyhedron.faces) {
        Vec3 normal;
        for (std::size_t i = 1; i + 1 < face.size(); ++i)
            normal += cross(face[i] - face.front(), face[i + 1] - face.front());
        const double magnitude = norm(normal);
        if (magnitude > 0) {
            normal = normal / magnitude;
            result.push_back({normal, dot(normal, face.front())});
        }
    }
    return result;
}


bool separated(const Polyhedron &a, const Polyhedron &b) {
    for (std::size_t axis = 0; axis < 3; ++axis)
        if (a.maximum[axis] <= b.minimum[axis] || b.maximum[axis] <= a.minimum[axis])
            return true;
    return false;
}


Polyhedron clipped(const Polyhedron &polyhedron, Plane plane) {
    constexpr double plane_relative_roundoff = 64 * std::numeric_limits<double>::epsilon();
    const double scale =
        std::max({norm(polyhedron.minimum), norm(polyhedron.maximum), std::abs(plane.distance)});
    const double roundoff = plane_relative_roundoff * scale;
    auto distance = [&](Vec3 point) {
        const double value = dot(plane.normal, point) - plane.distance;
        return std::abs(value) <= roundoff ? 0. : value;
    };
    bool inside = false, outside = false;
    for (const auto &face : polyhedron.faces)
        for (const auto point : face) {
            inside = inside || distance(point) < 0;
            outside = outside || distance(point) > 0;
        }
    if (!inside)
        return bounded({});
    if (!outside)
        return polyhedron;
    std::vector<Face> faces;
    Face boundary;
    auto append = [&](Face &points, Vec3 point) {
        if (std::none_of(points.begin(), points.end(), [&](Vec3 existing) {
                return norm(existing - point) <= roundoff;
            }))
            points.push_back(point);
    };
    for (const auto &face : polyhedron.faces) {
        Face remaining;
        for (std::size_t i = 0; i < face.size(); ++i) {
            const auto a = face[i], b = face[(i + 1) % face.size()];
            const double da = distance(a), db = distance(b);
            if (da <= 0)
                append(remaining, a);
            if ((da < 0 && db > 0) || (da > 0 && db < 0)) {
                const auto crossing = a + (da / (da - db)) * (b - a);
                append(remaining, crossing);
                append(boundary, crossing);
            }
            if (da == 0)
                append(boundary, a);
        }
        if (remaining.size() >= 3)
            faces.push_back(std::move(remaining));
    }
    if (boundary.size() >= 3) {
        Vec3 centre;
        for (const auto point : boundary)
            centre += point / boundary.size();
        const auto seed = std::abs(plane.normal.x) < .8 ? Vec3{1, 0, 0} : Vec3{0, 1, 0};
        const auto tangent = cross(plane.normal, seed) / norm(cross(plane.normal, seed));
        const auto bitangent = cross(plane.normal, tangent);
        std::sort(boundary.begin(), boundary.end(), [&](Vec3 a, Vec3 b) {
            return std::atan2(dot(a - centre, bitangent), dot(a - centre, tangent)) <
                   std::atan2(dot(b - centre, bitangent), dot(b - centre, tangent));
        });
        faces.push_back(std::move(boundary));
    }
    return bounded(std::move(faces));
}


std::vector<Polyhedron> subtract(const Polyhedron &a, const Polyhedron &b) {
    if (separated(a, b))
        return {a};
    const auto boundary = planes(b);
    auto intersection = a;
    for (const auto plane : boundary) {
        intersection = clipped(intersection, plane);
        if (intersection.faces.empty())
            return {a};
    }
    std::vector<Polyhedron> result;
    auto remaining = a;
    for (const auto plane : boundary) {
        auto outside = clipped(remaining, {-1 * plane.normal, -plane.distance});
        if (!outside.faces.empty())
            result.push_back(std::move(outside));
        remaining = clipped(remaining, plane);
        if (remaining.faces.empty())
            break;
    }
    return result;
}


VolumeMoments moments(const Polyhedron &polyhedron) {
    Vec3 anchor;
    std::size_t vertices = 0;
    for (const auto &face : polyhedron.faces)
        for (const auto vertex : face) {
            anchor += vertex;
            ++vertices;
        }
    anchor = anchor / vertices;
    VolumeMoments result;
    for (const auto &face : polyhedron.faces)
        for (std::size_t i = 1; i + 1 < face.size(); ++i) {
            const auto a = face.front(), b = face[i], c = face[i + 1];
            const double volume = dot(a - anchor, cross(b - anchor, c - anchor)) / 6;
            const auto sum = anchor + a + b + c;
            result.volume += volume;
            result.first += (volume / 4) * sum;
            result.second =
                result.second + (volume / 20) * (outer(sum, sum) + outer(anchor, anchor) +
                                                 outer(a, a) + outer(b, b) + outer(c, c));
        }
    return result;
}


VolumeMoments polyhedral_union_moments(const Region &region) {
    struct ParallelGroup {
        Quaternion orientation;
        std::vector<ConvexPrism> pieces;
    };
    std::vector<ParallelGroup> groups;
    for (auto prism : region.pieces()) {
        const auto orientation = prism.orientation;
        auto group = std::find_if(groups.begin(), groups.end(), [&](const auto &group) {
            const auto q = group.orientation;
            return q.w == orientation.w && q.x == orientation.x && q.y == orientation.y &&
                   q.z == orientation.z;
        });
        if (group == groups.end()) {
            groups.push_back({orientation, {}});
            group = groups.end() - 1;
        }
        prism.position = orientation.conjugate().rotate(prism.position);
        prism.orientation = {};
        group->pieces.push_back(std::move(prism));
    }

    std::vector<Polyhedron> occupied;
    for (const auto &group : groups) {
        const auto existing_count = occupied.size();
        for (auto prism : disjoint_prisms(Region{group.pieces})) {
            prism.orientation = group.orientation;
            std::vector<Polyhedron> remaining{polyhedron(prism)};
            for (std::size_t index = 0; index < existing_count; ++index) {
                const auto &existing = occupied[index];
                if (std::all_of(remaining.begin(), remaining.end(), [&](const auto &piece) {
                        return separated(piece, existing);
                    }))
                    continue;
                std::vector<Polyhedron> next;
                for (const auto &piece : remaining) {
                    auto difference = subtract(piece, existing);
                    next.insert(next.end(), std::make_move_iterator(difference.begin()),
                                std::make_move_iterator(difference.end()));
                }
                remaining = std::move(next);
                if (remaining.empty())
                    break;
            }
            occupied.insert(occupied.end(), std::make_move_iterator(remaining.begin()),
                            std::make_move_iterator(remaining.end()));
        }
    }
    VolumeMoments result;
    for (const auto &piece : occupied) {
        const auto contribution = moments(piece);
        result.volume += contribution.volume;
        result.first += contribution.first;
        result.second = result.second + contribution.second;
    }
    return result;
}
}


VolumeMoments moments(const Region &region) {
    if (std::any_of(region.pieces().begin(), region.pieces().end(), [](const auto &prism) {
            return prism.orientation.x != 0 || prism.orientation.y != 0;
        }))
        return polyhedral_union_moments(region);
    VolumeMoments result;
    for (const auto &prism : disjoint_prisms(region)) {
        const auto contribution = moments(prism);
        result.volume += contribution.volume;
        result.first += contribution.first;
        result.second = result.second + contribution.second;
    }
    return result;
}

}
