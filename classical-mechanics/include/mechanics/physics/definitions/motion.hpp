#pragma once

#include <mechanics/math/algebra/quaternion.hpp>

namespace mechanics::definitions {

// The configuration of a body: where its reference point is and how it is oriented.
class Configuration {
  public:
    Configuration(math::Vec3 position = {}, math::Quaternion orientation = {});

    math::Vec3 point_position(math::Vec3 reference_offset) const;
    math::Vec3 position() const { return position_; } // m, world frame
    math::Quaternion orientation() const { return orientation_; } // material to world frame

  private:
    math::Vec3 position_;
    math::Quaternion orientation_;
};


// Def. II: the quantity of motion of a body, measured in the world frame;
// angular momentum is taken about its centre of mass.
class QuantityOfMotion {
  public:
    QuantityOfMotion(math::Vec3 momentum = {}, math::Vec3 angular_momentum = {});

    math::Vec3 momentum() const { return momentum_; }
    math::Vec3 angular_momentum() const { return angular_momentum_; }
    math::Vec3 angular_momentum_about(math::Vec3 reference_point, math::Vec3 centre_of_mass) const;

  private:
    math::Vec3 momentum_;
    math::Vec3 angular_momentum_;
};
}
