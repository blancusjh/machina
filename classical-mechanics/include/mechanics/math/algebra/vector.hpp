#pragma once

#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>

namespace mechanics::math {

// Euclidean vector space: componentwise addition and scalar multiplication.
// The dot product defines its inner product; the cross product is alternating.
struct Vec3 {
    double x{}, y{}, z{};

    double &operator[](std::size_t index) { return index == 0 ? x : index == 1 ? y : z; }

    double operator[](std::size_t index) const { return index == 0 ? x : index == 1 ? y : z; }

    Vec3 operator+(Vec3 other) const { return {x + other.x, y + other.y, z + other.z}; }

    Vec3 operator-(Vec3 other) const { return {x - other.x, y - other.y, z - other.z}; }

    Vec3 operator-() const { return {-x, -y, -z}; }

    Vec3 operator*(double scalar) const { return {x * scalar, y * scalar, z * scalar}; }

    Vec3 operator/(double scalar) const { return *this * (1 / scalar); }

    Vec3 &operator+=(Vec3 other) { return *this = *this + other; }
};


inline Vec3 operator*(double scalar, Vec3 vector) {
    return vector * scalar;
}


inline double dot(Vec3 a, Vec3 b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}


inline Vec3 cross(Vec3 a, Vec3 b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}


inline double norm(Vec3 vector) {
    return std::sqrt(dot(vector, vector));
}


inline bool finite(Vec3 vector) {
    return std::isfinite(vector.x) && std::isfinite(vector.y) && std::isfinite(vector.z);
}


// Evaluate a scalar affine form, retaining the order of its coordinates.
inline double affine_form(std::span<const double> coefficients, std::span<const double> coordinates,
                          double constant) {
    if (coefficients.size() != coordinates.size())
        throw std::invalid_argument("an affine form requires matching dimensions");
    double value = constant;
    for (std::size_t coordinate = 0; coordinate < coefficients.size(); ++coordinate)
        value += coefficients[coordinate] * coordinates[coordinate];
    return value;
}
}
