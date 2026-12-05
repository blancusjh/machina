#include <algorithm>
#include <numbers>

#include <mechanics/math/algebra/tensor.hpp>

namespace mechanics::math {

Tensor3 identity() {
    return {{1, 0, 0, 0, 1, 0, 0, 0, 1}};
}


Tensor3 outer(Vec3 a, Vec3 b) {
    Tensor3 result;
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            result(i, j) = a[i] * b[j];
    return result;
}


double trace(const Tensor3 &tensor) {
    return tensor(0, 0) + tensor(1, 1) + tensor(2, 2);
}


Tensor3 operator+(const Tensor3 &a, const Tensor3 &b) {
    Tensor3 result;
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            result(i, j) = a(i, j) + b(i, j);
    return result;
}


Tensor3 operator-(const Tensor3 &a, const Tensor3 &b) {
    Tensor3 result;
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            result(i, j) = a(i, j) - b(i, j);
    return result;
}


Tensor3 operator*(double scalar, const Tensor3 &tensor) {
    Tensor3 result;
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            result(i, j) = scalar * tensor(i, j);
    return result;
}


namespace {

Vec3 eigenvector(const Tensor3 &tensor, double eigenvalue) {
    std::array<Vec3, 3> rows;
    for (std::size_t i = 0; i < 3; ++i) {
        rows[i] = {tensor(i, 0), tensor(i, 1), tensor(i, 2)};
        rows[i][i] -= eigenvalue;
    }
    Vec3 vector;
    for (std::size_t i = 0; i < 3; ++i) {
        auto candidate = math::cross(rows[i], rows[(i + 1) % 3]);
        if (math::dot(candidate, candidate) > math::dot(vector, vector))
            vector = candidate;
    }
    return vector / math::norm(vector);
}


Vec3 perpendicular(Vec3 vector) {
    const Vec3 axis =
        std::abs(vector.x) < std::abs(vector.y)
            ? (std::abs(vector.x) < std::abs(vector.z) ? Vec3{1, 0, 0} : Vec3{0, 0, 1})
            : (std::abs(vector.y) < std::abs(vector.z) ? Vec3{0, 1, 0} : Vec3{0, 0, 1});
    const auto result = math::cross(vector, axis);
    return result / math::norm(result);
}


}


SymmetricEigensystem eigensystem(const Tensor3 &symmetric) {
    // Closed-form solution of the real symmetric cubic.
    SymmetricEigensystem result;
    const auto &a = symmetric.values;
    const double off_diagonal = a[1] * a[1] + a[2] * a[2] + a[5] * a[5];
    if (off_diagonal == 0) {
        result.values = {a[0], a[4], a[8]};
        return result;
    }
    const double mean = (a[0] + a[4] + a[8]) / 3;
    const double spread = std::sqrt(((a[0] - mean) * (a[0] - mean) + (a[4] - mean) * (a[4] - mean) +
                                     (a[8] - mean) * (a[8] - mean) + 2 * off_diagonal) /
                                    6);
    const double b0 = (a[0] - mean) / spread, b1 = a[1] / spread, b2 = a[2] / spread;
    const double b4 = (a[4] - mean) / spread, b5 = a[5] / spread, b8 = (a[8] - mean) / spread;
    const double half_determinant =
        (b0 * (b4 * b8 - b5 * b5) - b1 * (b1 * b8 - b5 * b2) + b2 * (b1 * b5 - b4 * b2)) / 2;
    const double angle = std::acos(std::clamp(half_determinant, -1., 1.)) / 3;
    const double largest = mean + 2 * spread * std::cos(angle);
    const double smallest = mean + 2 * spread * std::cos(angle + 2 * std::numbers::pi / 3);
    const double middle = 3 * mean - largest - smallest;
    // The cubic loses relative accuracy at a repeated root. The isolated
    // eigenvector remains well conditioned; resolve its orthogonal plane by
    // the closed-form two-dimensional rotation, then use Rayleigh quotients.
    Vec3 x, z;
    if (largest - middle >= middle - smallest) {
        z = eigenvector(symmetric, largest);
        const auto u = perpendicular(z), v = cross(z, u);
        const double uu = dot(u, symmetric * u), uv = dot(u, symmetric * v),
                     vv = dot(v, symmetric * v);
        const double angle = std::atan2(-2 * uv, vv - uu) / 2;
        x = std::cos(angle) * u + std::sin(angle) * v;
    } else {
        x = eigenvector(symmetric, smallest);
        const auto u = perpendicular(x), v = cross(u, x);
        const double uu = dot(u, symmetric * u), uv = dot(u, symmetric * v),
                     vv = dot(v, symmetric * v);
        const double angle = std::atan2(2 * uv, uu - vv) / 2;
        z = std::cos(angle) * u + std::sin(angle) * v;
    }
    const auto y = cross(z, x);
    result.values = {dot(x, symmetric * x), dot(y, symmetric * y), dot(z, symmetric * z)};
    result.axes = Quaternion::from_basis(x, math::cross(z, x), z);
    return result;
}

}
