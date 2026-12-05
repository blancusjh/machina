#pragma once

#include <optional>

#include <mechanics/physics/constraints/equation.hpp>
#include <mechanics/physics/definitions/rigid_body.hpp>
#include <mechanics/physics/state.hpp>

namespace mechanics::constraints {

class IdealGearMesh {
  public:
    IdealGearMesh(BodyId first, BodyId second, BodyId carrier, double first_radius,
                  double second_radius, double rolling_constant);
    BodyId first() const { return first_; }
    BodyId second() const { return second_; }
    BodyId carrier() const { return carrier_; }
    double first_radius() const { return first_radius_; }
    double second_radius() const { return second_radius_; }
    double rolling_constant() const { return rolling_constant_; }

  private:
    BodyId first_;
    BodyId second_;
    BodyId carrier_;
    double first_radius_;
    double second_radius_;
    double rolling_constant_;
};


ConstraintEquation equation(const IdealGearMesh &constraint, const PhysicalState &state,
                            std::size_t rotating_body_count);

}


namespace mechanics {

using constraints::IdealGearMesh;


}
