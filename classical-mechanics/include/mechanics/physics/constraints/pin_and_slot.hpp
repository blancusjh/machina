#pragma once

#include <optional>

#include <mechanics/physics/constraints/equation.hpp>
#include <mechanics/physics/definitions/rigid_body.hpp>
#include <mechanics/physics/state.hpp>

namespace mechanics::constraints {

// Radial frictionless slot on the continuously rotating branch.
class PinAndSlot {
  public:
    PinAndSlot(BodyId pin, BodyId slot, BodyId carrier, double pin_radius, double centre_distance,
               double offset_direction);
    BodyId pin() const { return pin_; }
    BodyId slot() const { return slot_; }
    BodyId carrier() const { return carrier_; }
    double pin_radius() const { return pin_radius_; }
    double centre_distance() const { return centre_distance_; }
    double offset_direction() const { return offset_direction_; }

  private:
    BodyId pin_;
    BodyId slot_;
    BodyId carrier_;
    double pin_radius_;
    double centre_distance_;
    double offset_direction_;
};


// Displacement and derivatives for the pin, slot and carrier angles.
struct PinAndSlotEquation {
    double value{};
    double pin_derivative{};
    double slot_derivative{};
    double carrier_derivative{};
};


PinAndSlotEquation equation(const PinAndSlot &coupling, const PhysicalState &state);

}


namespace mechanics {

using constraints::PinAndSlot;


}
