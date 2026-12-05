#pragma once

#include <optional>

#include <mechanics/physics/definitions/rigid_body.hpp>
#include <mechanics/physics/state.hpp>

namespace mechanics::interactions {

class ViscousBearing {
  public:
    ViscousBearing(BodyId body, double coefficient, BodyId reference = 0);
    BodyId body() const { return body_; }
    double coefficient() const { return coefficient_; }
    BodyId reference() const { return reference_; }

  private:
    BodyId body_;
    double coefficient_;
    BodyId reference_;
};


double bearing_torque(const ViscousBearing &bearing, double relative_angular_velocity);
}


namespace mechanics {

using interactions::ViscousBearing;


}
