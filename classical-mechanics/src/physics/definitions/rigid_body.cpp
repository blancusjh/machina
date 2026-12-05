#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

#include <mechanics/physics/definitions/rigid_body.hpp>

namespace mechanics::definitions {

RigidBody::RigidBody(std::string name, double mass, math::Vec3 principal_inertia)
    : name_(std::move(name)),
      distribution_(mass, {},
                    math::Tensor3{{principal_inertia.x, 0, 0, 0, principal_inertia.y, 0, 0, 0,
                                   principal_inertia.z}}),
      reference_point_(), inertia_(distribution_.inertia()),
      principal_axes_{principal_inertia, {}} {
    if (!(principal_inertia.x > 0) || !(principal_inertia.y > 0) || !(principal_inertia.z > 0) ||
        !math::finite(principal_inertia))
        throw std::invalid_argument("a rigid body requires positive finite principal inertia");
    if (principal_inertia.x > principal_inertia.y + principal_inertia.z ||
        principal_inertia.y > principal_inertia.x + principal_inertia.z ||
        principal_inertia.z > principal_inertia.x + principal_inertia.y)
        throw std::invalid_argument(
            "principal inertia must satisfy the physical triangle inequalities");
}


RigidBody::RigidBody(std::string name, Matter matter, std::optional<math::Vec3> reference_point)
    : name_(std::move(name)), matter_(std::move(matter)),
      distribution_(matter_->mass_distribution()),
      reference_point_(reference_point.value_or(distribution_.centre_of_mass())),
      inertia_(distribution_.inertia_about(reference_point_)),
      principal_axes_(distribution_.principal_axes()) {
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            if (!std::isfinite(inertia_(i, j)))
                throw std::invalid_argument(
                    "a rigid body's reference point requires representable inertia");

    const auto moments = principal_axes_.values;
    if (!(moments.x > 0) || !(moments.y > 0) || !(moments.z > 0) || !math::finite(moments))
        throw std::invalid_argument(
            "a spatial rigid body requires positive finite principal inertia");

    constexpr double principal_moment_relative_roundoff =
        64 * std::numeric_limits<double>::epsilon();
    const double largest_moment = std::max({moments.x, moments.y, moments.z});
    const double roundoff = principal_moment_relative_roundoff * largest_moment;
    if (moments.x > moments.y + moments.z + roundoff ||
        moments.y > moments.x + moments.z + roundoff ||
        moments.z > moments.x + moments.y + roundoff)
        throw std::invalid_argument(
            "principal inertia must satisfy the physical triangle inequalities");
}

}
