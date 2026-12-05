#pragma once

#include <mechanics/math/algebra/vector.hpp>

namespace mechanics::definitions {

// The atomic element of matter: a quantity of matter located at a point.
class Particle {
  public:
    Particle(double mass, math::Vec3 position);

    double mass() const { return mass_; } // kg
    math::Vec3 position() const { return position_; } // m, material frame
    math::Vec3 momentum(math::Vec3 velocity) const;
    math::Vec3 angular_momentum(math::Vec3 velocity, math::Vec3 reference_point) const;

  private:
    double mass_;
    math::Vec3 position_;
};
}
