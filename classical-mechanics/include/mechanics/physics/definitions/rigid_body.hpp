#pragma once

#include <optional>
#include <string>

#include <mechanics/physics/definitions/collision.hpp>
#include <mechanics/physics/definitions/matter.hpp>

namespace mechanics::definitions {

// A rigid body: matter whose particle distances do not change. It is described by its mass
// distribution and a reference point; its configuration is the position of that point and
// an orientation, which satisfy rigidity by construction.
class RigidBody {
  public:
    // A body given by its mass and principal moments; its reference point is the centre of mass.
    RigidBody(std::string name, double mass, math::Vec3 principal_inertia);

    // A body whose mass distribution is that of its matter. Without a reference point, the
    // centre of mass is used.
    RigidBody(std::string name, Matter matter, std::optional<math::Vec3> reference_point = {});

    const std::string &name() const { return name_; }
    const std::optional<Matter> &matter() const { return matter_; }

    const MassDistribution &mass_distribution() const { return distribution_; }
    double mass() const { return distribution_.mass(); }
    math::Vec3 centre_of_mass() const { return distribution_.centre_of_mass(); } // material frame
    math::Vec3 reference_point() const { return reference_point_; }              // material frame

    const math::Tensor3 &inertia() const { return inertia_; } // about the reference point
    // The principal moments and axes, at the centre of mass.
    const math::SymmetricEigensystem &principal_axes() const { return principal_axes_; }
    math::Vec3 principal_inertia() const { return principal_axes_.values; }

    const std::optional<CollisionProperties> &collision_properties() const {
        return collision_properties_;
    }
    void set_collision_properties(std::optional<CollisionProperties> properties) {
        collision_properties_ = properties;
    }

  private:
    std::string name_;
    std::optional<Matter> matter_;
    MassDistribution distribution_;
    math::Vec3 reference_point_;
    math::Tensor3 inertia_;
    math::SymmetricEigensystem principal_axes_;
    std::optional<CollisionProperties> collision_properties_;
};

}


namespace mechanics {

using math::Vec3;
using math::Quaternion;
using definitions::BodyId;
using definitions::RigidBody;

}
