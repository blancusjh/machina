#pragma once

#include <optional>

#include <mechanics/physics/definitions/rigid_body.hpp>
#include <mechanics/physics/state.hpp>

namespace mechanics::interactions {

class TorsionalSpring {
  public:
    TorsionalSpring(BodyId body, BodyId reference, double stiffness, double rest_angle);
    BodyId body() const { return body_; }
    BodyId reference() const { return reference_; }
    double stiffness() const { return stiffness_; }
    double rest_angle() const { return rest_angle_; }

  private:
    BodyId body_;
    BodyId reference_;
    double stiffness_;
    double rest_angle_;
};


double spring_deformation(const TorsionalSpring &spring, const PhysicalState &state);


double spring_torque(const TorsionalSpring &spring, const PhysicalState &state);


}


namespace mechanics {

using interactions::TorsionalSpring;


}
