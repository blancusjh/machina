#pragma once

#include <mechanics/physics/constraints/equation.hpp>
#include <mechanics/physics/model.hpp>

namespace mechanics::constraints {

// Physical compatibility and virtual displacement normals for the rotor assembly.
class ConstraintSystem {
  public:
    const PhysicalModel &model;
    std::vector<ConstraintRow> jacobian;


    explicit ConstraintSystem(const PhysicalModel &model);


    std::vector<double> update(const PhysicalState &state);


    double row_velocity(const ConstraintRow &row, const PhysicalState &state) const;


    double residual(const PhysicalState &state);
};

}
