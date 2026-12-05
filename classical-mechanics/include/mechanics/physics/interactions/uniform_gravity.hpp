#pragma once

#include <optional>

#include <mechanics/physics/definitions/rigid_body.hpp>
#include <mechanics/physics/state.hpp>

namespace mechanics::interactions {

// Interaction with Earth outside the model, idealized as a uniform field.
class UniformGravity {
  public:
    UniformGravity(math::Vec3 acceleration);
    math::Vec3 acceleration() const { return acceleration_; }

  private:
    math::Vec3 acceleration_;
};


Vec3 gravitational_force(const UniformGravity &gravity, const RigidBody &body);


}


namespace mechanics {

using interactions::UniformGravity;


}
