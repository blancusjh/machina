#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <map>
#include <stdexcept>

#include <mechanics/math/geometry/polygon.hpp>
#include <mechanics/math/geometry/prism_union.hpp>

namespace mechanics::math {

namespace {

bool disjoint(PolygonBounds a, PolygonBounds b) {
    return a.xmax <= b.xmin || b.xmax <= a.xmin || a.ymax <= b.ymin || b.ymax <= a.ymin;
}


// Subtract a convex prism, partitioning the remainder into disjoint convex prisms.
// No voxelization or quadrature is used, and overlap is never counted twice.
std::vector<ConvexPrism> subtract(const ConvexPrism &a, const ConvexPrism &b) {
    if (a.upper <= b.lower || b.upper <= a.lower || disjoint(bounds(a.polygon), bounds(b.polygon)))
        return {a};
    auto intersection = a.polygon;
    for (std::size_t edge = 0; edge < b.polygon.size(); ++edge)
        intersection =
            keep_left_of(intersection, {b.polygon[edge], b.polygon[(edge + 1) % b.polygon.size()]});
    if (area(intersection) <= 0)
        return {a};
    std::vector<ConvexPrism> result;
    const double lower = std::max(a.lower, b.lower), upper = std::min(a.upper, b.upper);
    if (a.lower < lower)
        result.push_back({a.polygon, a.lower, lower});
    if (upper < a.upper)
        result.push_back({a.polygon, upper, a.upper});
    auto remainder = a.polygon;
    for (std::size_t edge = 0; edge < b.polygon.size() && !remainder.empty(); ++edge) {
        const auto start = b.polygon[edge], end = b.polygon[(edge + 1) % b.polygon.size()];
        auto outside = keep_right_of(remainder, {start, end});
        if (area(outside) > 0)
            result.push_back({std::move(outside), lower, upper});
        remainder = keep_left_of(remainder, {start, end});
    }
    return result;
}


}


std::vector<ConvexPrism> disjoint_prisms(const Region &region) {
    std::vector<ConvexPrism> occupied;
    std::vector<PolygonBounds> occupied_bounds;
    using Cell = std::pair<long long, long long>;
    std::map<Cell, std::vector<std::size_t>> cells;
    const auto extent = region.maximum() - region.minimum();
    const double cell_width = std::max(extent.x, extent.y) / std::sqrt(region.pieces().size());
    auto cell_bounds = [&](PolygonBounds box) {
        return std::array<long long, 4>{static_cast<long long>(std::floor(box.xmin / cell_width)),
                                        static_cast<long long>(std::floor(box.xmax / cell_width)),
                                        static_cast<long long>(std::floor(box.ymin / cell_width)),
                                        static_cast<long long>(std::floor(box.ymax / cell_width))};
    };
    std::vector<std::size_t> visited;
    std::size_t generation = 0;
    for (auto prism : region.pieces()) {
        if (prism.orientation.x != 0 || prism.orientation.y != 0)
            throw std::invalid_argument(
                "nonparallel prism differences require polyhedral partitioning");
        for (auto &vertex : prism.polygon) {
            vertex = prism.orientation.rotate(vertex) + prism.position;
            vertex.z = 0;
        }
        prism.lower += prism.position.z;
        prism.upper += prism.position.z;
        prism.position = {};
        prism.orientation = {};
        std::vector<ConvexPrism> remaining{prism};
        const auto prism_bounds = bounds(prism.polygon);
        const auto box_cells = cell_bounds(prism_bounds);
        std::vector<std::size_t> candidates;
        ++generation;
        for (auto x = box_cells[0]; x <= box_cells[1]; ++x)
            for (auto y = box_cells[2]; y <= box_cells[3]; ++y)
                if (const auto found = cells.find({x, y}); found != cells.end())
                    for (const auto index : found->second)
                        if (visited[index] != generation) {
                            visited[index] = generation;
                            candidates.push_back(index);
                        }
        std::sort(candidates.begin(), candidates.end());
        for (const auto index : candidates) {
            const auto &existing = occupied[index];
            if (prism.upper <= existing.lower || existing.upper <= prism.lower ||
                disjoint(prism_bounds, occupied_bounds[index]))
                continue;
            std::vector<ConvexPrism> next;
            for (auto &piece : remaining) {
                if (piece.upper <= existing.lower || existing.upper <= piece.lower ||
                    disjoint(bounds(piece.polygon), occupied_bounds[index])) {
                    next.push_back(std::move(piece));
                    continue;
                }
                auto difference = subtract(piece, existing);
                next.insert(next.end(), std::make_move_iterator(difference.begin()),
                            std::make_move_iterator(difference.end()));
            }
            remaining = std::move(next);
            if (remaining.empty())
                break;
        }
        for (const auto &piece : remaining) {
            const auto box = bounds(piece.polygon);
            const auto index = occupied_bounds.size();
            occupied_bounds.push_back(box);
            visited.push_back(0);
            const auto box_cells = cell_bounds(box);
            for (auto x = box_cells[0]; x <= box_cells[1]; ++x)
                for (auto y = box_cells[2]; y <= box_cells[3]; ++y)
                    cells[{x, y}].push_back(index);
        }
        occupied.insert(occupied.end(), std::make_move_iterator(remaining.begin()),
                        std::make_move_iterator(remaining.end()));
    }
    return occupied;
}


}
