#pragma once

#include <stdexcept>

#include <mechanics/math/algebra/vector.hpp>

namespace mechanics::math {

// The Hamilton product is associative and generally noncommutative.
// Unit quaternions act as norm-preserving active rotations.
// Hamilton quaternion; active body-to-world rotation. Identity is the default.
struct Quaternion {
    double w{1}, x{}, y{}, z{};

    Quaternion operator*(Quaternion other) const {
        return {w * other.w - x * other.x - y * other.y - z * other.z,
                w * other.x + x * other.w + y * other.z - z * other.y,
                w * other.y - x * other.z + y * other.w + z * other.x,
                w * other.z + x * other.y - y * other.x + z * other.w};
    }

    Quaternion conjugate() const { return {w, -x, -y, -z}; }

    double squared_norm() const { return w * w + x * x + y * y + z * z; }

    Quaternion normalized() const {
        double magnitude = std::sqrt(squared_norm());

        if (!(magnitude > 0) || !std::isfinite(magnitude))
            throw std::invalid_argument("invalid orientation");

        return {w / magnitude, x / magnitude, y / magnitude, z / magnitude};
    }

    Vec3 rotate(Vec3 vector) const {
        Vec3 imaginary{x, y, z};

        return vector + 2 * cross(imaginary, cross(imaginary, vector) + w * vector);
    }

    static Quaternion from_basis(Vec3 x, Vec3 y, Vec3 z);

    // Smallest rotation from the canonical z axis; antiparallel uses a half-turn about x.
    static Quaternion from_z_axis(Vec3 axis);

    static Quaternion axis_angle(Vec3 axis, double angle) {
        double magnitude = norm(axis);

        if (!(magnitude > 0))
            throw std::invalid_argument("zero rotation axis");
        double sine_scale = std::sin(angle / 2) / magnitude;

        return {std::cos(angle / 2), axis.x * sine_scale, axis.y * sine_scale, axis.z * sine_scale};
    }
};


}
