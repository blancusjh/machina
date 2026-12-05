#include <algorithm>
#include <cmath>

#include <mechanics/physics/constraints/system.hpp>
#include <mechanics/physics/kinematics/rigid_motion.hpp>
#include <mechanics/physics/observables/momentum.hpp>

namespace mechanics::constraints {

ConstraintSystem::ConstraintSystem(const PhysicalModel &model) : model(model) {}


std::vector<double> ConstraintSystem::update(const PhysicalState &state) {
    jacobian.clear();
    std::vector<double> values;

    for (const auto &mesh : model.gear_meshes()) {
        auto constraint = equation(mesh, state, model.bodies().size());
        values.push_back(constraint.value);
        jacobian.push_back(std::move(constraint.jacobian));
    }

    for (const auto &coupling : model.pin_and_slots()) {
        auto constraint = equation(coupling, state);
        ConstraintRow row(model.bodies().size());
        row[coupling.pin()] = constraint.pin_derivative;
        row[coupling.slot()] = constraint.slot_derivative;

        if (coupling.carrier() != 0)
            row[coupling.carrier()] = constraint.carrier_derivative;

        values.push_back(constraint.value);
        jacobian.push_back(std::move(row));
    }

    return values;
}


double ConstraintSystem::row_velocity(const ConstraintRow &row, const PhysicalState &state) const {
    double velocity = 0;

    const auto angular_velocities = model.angular_velocities(state);
    for (BodyId body : model.hinged_body_ids())
        velocity += row[body] * angular_velocities[body];

    return velocity;
}


double ConstraintSystem::residual(const PhysicalState &state) {
    double error = 0;

    for (double value : update(state))
        error = std::max(error, std::abs(value));

    return error;
}

}
