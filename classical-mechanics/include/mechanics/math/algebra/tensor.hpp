#pragma once

#include <array>

#include <mechanics/math/algebra/quaternion.hpp>

namespace mechanics::math {

// A Cartesian rank-two tensor acts linearly on vectors; entries are row-major.
struct Tensor3 {
    std::array<double, 9> values{};

    double operator()(std::size_t i, std::size_t j) const { return values[3 * i + j]; }
    double &operator()(std::size_t i, std::size_t j) { return values[3 * i + j]; }

    Vec3 operator*(Vec3 vector) const {
        return {values[0] * vector.x + values[1] * vector.y + values[2] * vector.z,
                values[3] * vector.x + values[4] * vector.y + values[5] * vector.z,
                values[6] * vector.x + values[7] * vector.y + values[8] * vector.z};
    }
};


Tensor3 identity();


Tensor3 outer(Vec3 a, Vec3 b);


double trace(const Tensor3 &tensor);


Tensor3 operator+(const Tensor3 &a, const Tensor3 &b);


Tensor3 operator-(const Tensor3 &a, const Tensor3 &b);


Tensor3 operator*(double scalar, const Tensor3 &tensor);


struct SymmetricEigensystem {
    Vec3 values;
    Quaternion axes;
};


SymmetricEigensystem eigensystem(const Tensor3 &symmetric);

}
