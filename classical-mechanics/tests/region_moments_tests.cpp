#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>

#include <mechanics/math/geometry/moments.hpp>
#include <mechanics/math/geometry/polygon.hpp>

using namespace mechanics::math;


namespace {

void near(double actual, double expected, double tolerance, const char *condition) {
    if (std::abs(actual - expected) > tolerance)
        throw std::runtime_error(condition);
}


void box_moments() {
    const auto box = solid_box({1, 2, 3});
    Region value = *box;
    value = Region(box->pieces());
    const auto integral = moments(value);
    near(integral.volume, 6, 1e-13, "box volume");
    near(norm(integral.first), 0, 1e-13, "box first moment");
    const Vec3 diagonal{.5, 2, 4.5};
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            near(integral.second(i, j), i == j ? diagonal[i] : 0, 1e-13, "box second moment");

    auto prism = box->pieces().front();
    const Vec3 offset{4, -3, 2};
    const auto rotation = Quaternion::axis_angle({0, 0, 1}, .37);
    for (auto &vertex : prism.polygon) {
        vertex = rotation.rotate(vertex) + offset;
        vertex.z = 0;
    }
    prism.lower += offset.z;
    prism.upper += offset.z;
    const auto translated = moments(Region({prism}));
    near(translated.volume, 6, 1e-12, "translated volume");
    near(norm(translated.first - 6 * offset), 0, 1e-12, "translated first moment");
    Tensor3 expected = 6 * outer(offset, offset);
    for (std::size_t i = 0; i < 3; ++i) {
        Vec3 axis;
        axis[i] = 1;
        const auto rotated = rotation.rotate(axis);
        expected = expected + diagonal[i] * outer(rotated, rotated);
    }
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            near(translated.second(i, j), expected(i, j), 2e-12,
                 "translated and rotated second moment");
}


void spatially_placed_region_moments() {
    const auto box = solid_box({1, 2, 3});
    const Vec3 offset{4, -3, 2};
    const auto rotation = Quaternion::axis_angle(Vec3{1, 2, -3} / std::sqrt(14.), .73);
    const auto integral = moments(box->placed(offset, rotation));
    near(integral.volume, 6, 2e-13, "spatially rotated box volume");
    near(norm(integral.first - 6 * offset), 0, 2e-12, "spatially rotated box first moment");
    const Vec3 diagonal{.5, 2, 4.5};
    auto expected = 6 * outer(offset, offset);
    for (std::size_t i = 0; i < 3; ++i) {
        Vec3 axis;
        axis[i] = 1;
        const auto rotated = rotation.rotate(axis);
        expected = expected + diagonal[i] * outer(rotated, rotated);
    }
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            near(integral.second(i, j), expected(i, j), 2e-12,
                 "spatially rotated box second moments obey tensor transformation and Steiner");

    auto pieces = solid_box({4, 4, 4})->pieces();
    const auto contained = box->placed({}, rotation);
    pieces.insert(pieces.end(), contained.pieces().begin(), contained.pieces().end());
    const auto contained_union = moments(Region{pieces});
    near(contained_union.volume, 64, 2e-12, "contained rotated prism adds no occupied volume");
    for (std::size_t i = 0; i < 3; ++i)
        near(contained_union.second(i, i), 64. * 16 / 12, 2e-12,
             "contained rotated prism adds no mass moments");

    pieces = solid_box({2, 1, 1})->pieces();
    const auto crossing =
        solid_box({2, 1, 1})->placed({}, Quaternion::axis_angle({0, 1, 0}, std::numbers::pi / 2));
    pieces.insert(pieces.end(), crossing.pieces().begin(), crossing.pieces().end());
    const auto cross_union = moments(Region{pieces});
    near(cross_union.volume, 3, 2e-13, "crossed prism union counts the central cube once");
    near(norm(cross_union.first), 0, 2e-13, "crossed prism union centre");
    near(cross_union.second(0, 0), .75, 2e-13, "crossed prism union x second moment");
    near(cross_union.second(1, 1), .25, 2e-13, "crossed prism union y second moment");
    near(cross_union.second(2, 2), .75, 2e-13, "crossed prism union z second moment");
}


void union_moments() {
    const auto box = solid_box({1, 2, 3});
    auto pieces = box->pieces();
    auto shifted = pieces.front();
    for (auto &vertex : shifted.polygon)
        vertex.x += .5;
    pieces.push_back(shifted);
    // A third copy contributes no additional occupied volume.
    pieces.push_back(pieces.front());
    const auto integral = moments(Region(pieces));
    near(integral.volume, 9, 1e-13, "union volume counts overlap once");
    near(integral.first.x, 9 * .25, 1e-13, "union first moment");
    near(integral.second(0, 0), 9 * (1.5 * 1.5 / 12 + .25 * .25), 1e-13, "union second moment");
    near(integral.second(1, 1), 3, 1e-13, "union y second moment");
    near(integral.second(2, 2), 6.75, 1e-13, "union z second moment");
}


void round_region_moments(double inner) {
    constexpr double radius = .01, height = .02;
    const double volume = std::numbers::pi * (radius * radius - inner * inner) * height;
    const double radial_second = volume * (radius * radius + inner * inner) / 2;
    double previous_volume_error = 0, previous_second_error = 0;
    for (const unsigned facets : {64, 128, 256}) {
        std::vector<ConvexPrism> pieces;
        for (unsigned index = 0; index < facets; ++index) {
            const double a = 2 * std::numbers::pi * index / facets;
            const double b = 2 * std::numbers::pi * (index + 1) / facets;
            const Vec3 u{std::cos(a), std::sin(a), 0}, v{std::cos(b), std::sin(b), 0};
            Polygon polygon{inner * u, radius * u, radius * v};
            if (inner > 0)
                polygon.push_back(inner * v);
            pieces.push_back({polygon, -height / 2, height / 2});
        }
        const auto integral = moments(Region(pieces));
        const double volume_error = std::abs(integral.volume - volume);
        const double second_error =
            std::abs(integral.second(0, 0) + integral.second(1, 1) - radial_second);
        if (previous_volume_error) {
            near(previous_volume_error / volume_error, 4, .02, "cylinder volume order");
            near(previous_second_error / second_error, 4, .02, "cylinder second moment order");
        }
        near(integral.second(2, 2), integral.volume * height * height / 12, 1e-22,
             "exact extrusion moment");
        previous_volume_error = volume_error;
        previous_second_error = second_error;
    }
}


void half_planes() {
    const Polygon polygon{{-1, -1, 0}, {1, -1, 0}, {1, 1, 0}, {-1, 1, 0}};
    const Edge edge{{0, -1, 0}, {0, 1, 0}};
    near(area(keep_left_of(polygon, edge)), 2, 1e-15, "left half-plane area");
    near(area(keep_right_of(polygon, edge)), 2, 1e-15, "right half-plane area");
    near(bounds(keep_left_of(polygon, edge)).xmax, 0, 1e-15, "left half-plane bound");
    near(bounds(keep_right_of(polygon, edge)).xmin, 0, 1e-15, "right half-plane bound");
}

}


int main() {
    try {
        box_moments();
        spatially_placed_region_moments();
        union_moments();
        round_region_moments(0);
        round_region_moments(.004);
        half_planes();
        std::cout << "Region integrals, overlapping unions and half-plane clipping passed\n";
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
