#include <algorithm>
#include <array>
#include <limits>
#include <optional>
#include <unordered_map>

#include <mechanics/math/geometry/separation.hpp>

namespace mechanics::math {

namespace {

// Cross products of unit directions: indistinguishable parallel axes.
constexpr double minimum_separating_axis_sine = 1e-12;


struct Bounds {
    Vec3 low, high;
};


Bounds merge(Bounds first, Bounds second) {
    for (int k = 0; k < 3; ++k) {
        first.low[k] = std::min(first.low[k], second.low[k]);
        first.high[k] = std::max(first.high[k], second.high[k]);
    }

    return first;
}


struct Node {
    Bounds bounds;
    std::size_t begin{}, end{}, left{}, right{};
};


struct Tree {
    std::weak_ptr<const Region> owner;
    std::vector<Node> nodes;
    std::vector<std::size_t> order;
    std::vector<Bounds> piece_bounds;


    explicit Tree(const RegionShape &shape) : owner(shape) {
        const auto &p = shape->pieces();
        std::vector<Bounds> bounds;

        for (std::size_t i = 0; i < p.size(); ++i) {
            auto first = p[i].polygon.front(), second = first;

            for (auto v : p[i].polygon)
                for (int k = 0; k < 2; ++k) {
                    first[k] = std::min(first[k], v[k]);
                    second[k] = std::max(second[k], v[k]);
                }
            first.z = p[i].lower;
            second.z = p[i].upper;
            const auto &prism = p[i];
            const bool placed = prism.position.x != 0 || prism.position.y != 0 ||
                                prism.position.z != 0 || prism.orientation.w != 1 ||
                                prism.orientation.x != 0 || prism.orientation.y != 0 ||
                                prism.orientation.z != 0;
            if (placed) {
                first = {std::numeric_limits<double>::infinity(),
                         std::numeric_limits<double>::infinity(),
                         std::numeric_limits<double>::infinity()};
                second = -1 * first;
                for (auto vertex : prism.polygon)
                    for (double height : {prism.lower, prism.upper}) {
                        vertex.z = height;
                        const auto point = prism.position + prism.orientation.rotate(vertex);
                        for (std::size_t axis = 0; axis < 3; ++axis) {
                            first[axis] = std::min(first[axis], point[axis]);
                            second[axis] = std::max(second[axis], point[axis]);
                        }
                    }
            }
            bounds.push_back({first, second});
            order.push_back(i);
        }
        auto build = [&](auto &&self, std::size_t begin, std::size_t end) -> std::size_t {
            Bounds box = bounds[order[begin]];

            for (auto i = begin + 1; i < end; ++i)
                box = merge(box, bounds[order[i]]);
            auto id = nodes.size();
            nodes.push_back({box, begin, end});

            if (end - begin > 4) {
                auto first = (bounds[order[begin]].low + bounds[order[begin]].high) / 2;
                Vec3 low = first, high = first;

                for (auto i = begin + 1; i < end; ++i) {
                    auto centre = (bounds[order[i]].low + bounds[order[i]].high) / 2;

                    for (int k = 0; k < 3; ++k) {
                        low[k] = std::min(low[k], centre[k]);
                        high[k] = std::max(high[k], centre[k]);
                    }
                }
                auto d = high - low;
                int axis = d.y > d.x ? 1 : 0;

                if (d.z > d[axis])
                    axis = 2;
                auto mid = (begin + end) / 2;
                std::nth_element(order.begin() + begin, order.begin() + mid, order.begin() + end,
                                 [&](auto first, auto second) {
                                     return bounds[first].low[axis] + bounds[first].high[axis] <
                                            bounds[second].low[axis] + bounds[second].high[axis];
                                 });
                auto l = self(self, begin, mid), r = self(self, mid, end);
                nodes[id].left = l;
                nodes[id].right = r;
            }

            return id;
        };
        build(build, 0, p.size());
        piece_bounds = std::move(bounds);
    }
};


const Tree &tree(const RegionShape &shape) {
    // Derived geometric acceleration data never becomes physical model data.
    thread_local std::unordered_map<const Region *, Tree> cache;
    auto found = cache.find(shape.get());

    if (found != cache.end() && !found->second.owner.expired())
        return found->second;

    if (found != cache.end())
        cache.erase(found);

    for (auto i = cache.begin(); i != cache.end();) {
        if (i->second.owner.expired())
            i = cache.erase(i);
        else
            ++i;
    }

    return cache.try_emplace(shape.get(), shape).first->second;
}


Bounds world_bounds(Bounds second, const Pose &p) {
    auto c = (second.low + second.high) / 2, e = (second.high - second.low) / 2;
    auto centre = p.position + p.rotation.rotate(c);
    auto x = p.rotation.rotate({e.x, 0, 0}), y = p.rotation.rotate({0, e.y, 0}),
         z = p.rotation.rotate({0, 0, e.z});
    Vec3 extent{std::abs(x.x) + std::abs(y.x) + std::abs(z.x),
                std::abs(x.y) + std::abs(y.y) + std::abs(z.y),
                std::abs(x.z) + std::abs(y.z) + std::abs(z.z)};

    return {centre - extent, centre + extent};
}


bool bounds_separated(Bounds first, Bounds second, double allowance) {
    for (int k = 0; k < 3; ++k)
        if (std::max(first.low[k] - second.high[k], second.low[k] - first.high[k]) >= allowance)
            return true;

    return false;
}


struct Points {
    std::array<Vec3, 8> local{};
    std::vector<Vec3> expanded;
    std::size_t count{};


    void push_back(Vec3 p) {
        if (count < local.size() && expanded.empty())
            local[count] = p;
        else {
            if (expanded.empty())
                expanded.assign(local.begin(), local.end());
            expanded.push_back(p);
        }
        ++count;
    }


    const Vec3 *begin() const { return expanded.empty() ? local.data() : expanded.data(); }


    const Vec3 *end() const { return begin() + count; }


    const Vec3 &operator[](std::size_t i) const { return begin()[i]; }


    const Vec3 &front() const { return (*this)[0]; }


    std::size_t size() const { return count; }


    bool empty() const { return count == 0; }
};


struct Prism {
    Points vertices, normals, edges, velocities;
    double acceleration{}, lower{}, upper{}, vertical_displacement{};
    bool planar{};
};


Prism transformed(const ConvexPrism &p, const Pose &region_pose, const Motion *motion = nullptr,
                  bool planar = false) {
    const bool placed = p.position.x != 0 || p.position.y != 0 || p.position.z != 0 ||
                        p.orientation.w != 1 || p.orientation.x != 0 || p.orientation.y != 0 ||
                        p.orientation.z != 0;
    const Pose pose = placed ? Pose{region_pose.position + region_pose.rotation.rotate(p.position),
                                    region_pose.rotation * p.orientation}
                             : region_pose;
    planar = planar && pose.rotation.x == 0 && pose.rotation.y == 0;
    Prism r;
    r.normals.push_back(pose.rotation.rotate({0, 0, 1}));
    r.edges = r.normals;
    r.planar = planar;
    r.lower = pose.position.z + p.lower;
    r.upper = pose.position.z + p.upper;

    if (motion)
        r.vertical_displacement = motion->linear.z;

    if (motion)
        r.acceleration = motion->acceleration;

    for (std::size_t i = 0; i < p.polygon.size(); ++i) {
        auto v = p.polygon[i], next = p.polygon[(i + 1) % p.polygon.size()];
        auto edge = next - v;
        r.edges.push_back(pose.rotation.rotate(edge / math::norm(edge)));
        r.normals.push_back(pose.rotation.rotate({edge.y, -edge.x, 0}) / math::norm(edge));

        for (unsigned side = 0; side < (r.planar ? 1u : 2u); ++side) {
            v.z = r.planar ? 0 : side ? p.upper : p.lower;
            auto point = pose.position + pose.rotation.rotate(v);
            r.vertices.push_back(point);

            if (motion)
                r.velocities.push_back(motion->linear +
                                       math::cross(motion->angular, point - motion->pivot));
        }
    }

    return r;
}


bool separated(const Prism &first, const Prism &second, double allowance) {
    bool planar = first.planar && second.planar;

    if (planar) {
        double relative_vertical_displacement =
            second.vertical_displacement - first.vertical_displacement;

        if (std::max(second.lower - first.upper, first.lower - second.upper) -
                std::abs(relative_vertical_displacement) / 2 >=
            allowance)
            return true;
    }
    auto axis = [&](Vec3 n) {
        double norm = math::norm(n);

        if (norm < minimum_separating_axis_sine)
            return false;
        n = n / norm;

        if (!first.velocities.empty()) {
            double forward = std::numeric_limits<double>::infinity(), reverse = forward;
            // A fixed separating axis certifies all material points for the
            // whole interval. Linear support extrema occur at its endpoints;
            // Taylor remainder is bounded by |acceleration| * (1/2)^2 / 2.
            for (double t : {-.5, .5}) {
                double first_lower = std::numeric_limits<double>::infinity(),
                       first_upper = -first_lower, second_lower = first_lower,
                       second_upper = -first_lower;

                for (std::size_t i = 0; i < first.vertices.size(); ++i) {
                    double x = math::dot(first.vertices[i] + t * first.velocities[i], n);
                    first_lower = std::min(first_lower, x - first.acceleration / 8);
                    first_upper = std::max(first_upper, x + first.acceleration / 8);
                }

                for (std::size_t i = 0; i < second.vertices.size(); ++i) {
                    double x = math::dot(second.vertices[i] + t * second.velocities[i], n);
                    second_lower = std::min(second_lower, x - second.acceleration / 8);
                    second_upper = std::max(second_upper, x + second.acceleration / 8);
                }
                forward = std::min(forward, second_lower - first_upper);
                reverse = std::min(reverse, first_lower - second_upper);
            }

            return std::max(forward, reverse) >= 0;
        }
        double first_lower = std::numeric_limits<double>::infinity(), first_upper = -first_lower,
               second_lower = first_lower, second_upper = -first_lower;

        for (auto v : first.vertices) {
            double x = math::dot(v, n);
            first_lower = std::min(first_lower, x);
            first_upper = std::max(first_upper, x);
        }

        for (auto v : second.vertices) {
            double x = math::dot(v, n);
            second_lower = std::min(second_lower, x);
            second_upper = std::max(second_upper, x);
        }

        return std::max(first_lower - second_upper, second_lower - first_upper) >= allowance;
    };

    for (std::size_t i = planar ? 1 : 0; i < first.normals.size(); ++i)
        if (axis(first.normals[i]))
            return true;

    for (std::size_t i = planar ? 1 : 0; i < second.normals.size(); ++i)
        if (axis(second.normals[i]))
            return true;

    if (math::norm(math::cross(first.normals.front(), second.normals.front())) >
        minimum_separating_axis_sine)
        for (auto first_edge : first.edges)
            for (auto second_edge : second.edges)
                if (axis(math::cross(first_edge, second_edge)))
                    return true;

    return false;
}


}


bool shapes_separated(const RegionShape &first_shape, const Pose &first_pose,
                      const RegionShape &second_shape, const Pose &second_pose, double allowance,
                      const Motion *first_motion, const Motion *second_motion) {
    const auto &first_tree = tree(first_shape);
    const auto &second_tree = tree(second_shape);
    bool planar =
        first_pose.rotation.x == 0 && first_pose.rotation.y == 0 && second_pose.rotation.x == 0 &&
        second_pose.rotation.y == 0 &&
        (!first_motion || (first_motion->angular.x == 0 && first_motion->angular.y == 0)) &&
        (!second_motion || (second_motion->angular.x == 0 && second_motion->angular.y == 0));
    auto visit = [&](auto &&self, std::size_t first_node, std::size_t second_node) -> bool {
        const auto &first_node_data = first_tree.nodes[first_node];
        const auto &second_node_data = second_tree.nodes[second_node];

        if (bounds_separated(world_bounds(first_node_data.bounds, first_pose),
                             world_bounds(second_node_data.bounds, second_pose), allowance))
            return true;

        if (first_node_data.left)
            return self(self, first_node_data.left, second_node) &&
                   self(self, first_node_data.right, second_node);

        if (second_node_data.left)
            return self(self, first_node, second_node_data.left) &&
                   self(self, first_node, second_node_data.right);
        std::array<Bounds, 4> second_bounds;
        std::array<std::optional<Prism>, 4> second_prisms;

        for (auto j = second_node_data.begin; j < second_node_data.end; ++j)
            second_bounds[j - second_node_data.begin] =
                world_bounds(second_tree.piece_bounds[second_tree.order[j]], second_pose);

        for (auto i = first_node_data.begin; i < first_node_data.end; ++i) {
            auto bounds = world_bounds(first_tree.piece_bounds[first_tree.order[i]], first_pose);
            std::optional<Prism> first_prism;

            for (auto j = second_node_data.begin; j < second_node_data.end; ++j) {
                if (bounds_separated(bounds, second_bounds[j - second_node_data.begin], allowance))
                    continue;

                if (!first_prism)
                    first_prism = transformed(first_shape->pieces()[first_tree.order[i]],
                                              first_pose, first_motion, planar);
                auto &second_prism = second_prisms[j - second_node_data.begin];

                if (!second_prism)
                    second_prism = transformed(second_shape->pieces()[second_tree.order[j]],
                                               second_pose, second_motion, planar);

                if (!separated(*first_prism, *second_prism, allowance))
                    return false;
            }
        }

        return true;
    };

    return visit(visit, 0, 0);
}


}
