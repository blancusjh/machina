#include <mechanics/math/algebra/quaternion.hpp>

namespace mechanics::math {

Quaternion Quaternion::from_basis(Vec3 x, Vec3 y, Vec3 z) {
    // Quaternion of an orthonormal, right-handed eigenbasis (columns x, y, z).
    Quaternion q;
    const double trace = x.x + y.y + z.z;
    if (trace > 0) {
        const double scale = 2 * std::sqrt(1 + trace);
        q = {scale / 4, (y.z - z.y) / scale, (z.x - x.z) / scale, (x.y - y.x) / scale};
    } else if (x.x > y.y && x.x > z.z) {
        const double scale = 2 * std::sqrt(1 + x.x - y.y - z.z);
        q = {(y.z - z.y) / scale, scale / 4, (y.x + x.y) / scale, (z.x + x.z) / scale};
    } else if (y.y > z.z) {
        const double scale = 2 * std::sqrt(1 + y.y - x.x - z.z);
        q = {(z.x - x.z) / scale, (y.x + x.y) / scale, scale / 4, (z.y + y.z) / scale};
    } else {
        const double scale = 2 * std::sqrt(1 + z.z - x.x - y.y);
        q = {(x.y - y.x) / scale, (z.x + x.z) / scale, (z.y + y.z) / scale, scale / 4};
    }
    return q.normalized();
}


Quaternion Quaternion::from_z_axis(Vec3 axis) {
    const double magnitude = norm(axis);
    if (!(magnitude > 0) || !std::isfinite(magnitude))
        throw std::invalid_argument("rotation axis must be finite and nonzero");
    const auto z = axis / magnitude;

    if (z.x == 0 && z.y == 0)
        return z.z > 0 ? Quaternion{} : Quaternion{0, 1, 0, 0};

    return Quaternion{1 + z.z, -z.y, z.x, 0}.normalized();
}
}
