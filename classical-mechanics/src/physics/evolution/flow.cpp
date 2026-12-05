#include <algorithm>
#include <cmath>
#include <stdexcept>

#include <mechanics/numerics/certification/solid_sweep.hpp>
#include <mechanics/physics/constraints/nonpenetration.hpp>
#include <mechanics/physics/evolution/flow.hpp>

namespace mechanics::evolution {

namespace {

EvolutionResult evolve_with_method(const PhysicalModel &model, const PhysicalState &initial,
                                   double duration, const definitions::ForceSystem &external,
                                   numerics::integration::IntegrationStep step,
                                   const EvolutionOptions &options) {

    if (initial.bodies().size() != model.bodies().size())
        throw std::invalid_argument("state/model dimensions");
    for (BodyId body = 1; body < model.bodies().size(); ++body)
        if (model.hinge(body) ? !std::holds_alternative<HingedBodyState>(initial.body(body))
                              : !std::holds_alternative<FreeBodyState>(initial.body(body)))
            throw std::invalid_argument("a body state must use its parametrized coordinates");
    for (const auto &stop : model.angular_stops())
        if (initial.hinged(stop.body()).angle() <
                stop.lower() - options.angular_stop_gap_tolerance ||
            initial.hinged(stop.body()).angle() > stop.upper() + options.angular_stop_gap_tolerance)
            throw std::invalid_argument("state penetrates angular stop");
    numerics::certification::verify_solid_sweep(model, initial, initial);

    if (!std::isfinite(duration) || duration < 0)
        throw std::invalid_argument("duration must be finite and nonnegative");

    if (!std::isfinite(initial.time() + duration) ||
        (duration > 0 && initial.time() + duration <= initial.time()))
        throw std::invalid_argument("requested time increment is not representable");

    if (!(options.max_step > 0) || !std::isfinite(options.max_step) ||
        !(options.constraint_displacement_tolerance > 0) ||
        !std::isfinite(options.constraint_displacement_tolerance) ||
        !(options.constraint_velocity_tolerance > 0) ||
        !std::isfinite(options.constraint_velocity_tolerance) ||
        !(options.angular_stop_gap_tolerance > 0) ||
        !std::isfinite(options.angular_stop_gap_tolerance) || !options.max_substeps ||
        !options.max_contact_iterations || !options.max_projection_iterations)
        throw std::invalid_argument("invalid evolution options");

    const auto existing_body = [&](BodyId body) {
        return body < model.bodies().size();
    };
    for (const auto &force : external.forces())
        if (!existing_body(force.body()))
            throw std::invalid_argument("external force requires an existing body");
    for (const auto &torque : external.torques())
        if (!existing_body(torque.body()))
            throw std::invalid_argument("external torque requires an existing body");

    if (!model.pin_and_slots().empty() && !model.angular_stops().empty())
        throw std::invalid_argument(
            "nonlinear pin-and-slot with angular impacts is not supported yet");

    if (!model.angular_stops().empty() &&
        std::any_of(model.solids().begin(), model.solids().end(),
                    [](const Solid &solid) {
                        return bool(solid.rigid_body());
                    }) &&
        std::any_of(model.solids().begin(), model.solids().end(), [](const Solid &solid) {
            return (solid.rotor() != 0);
        }))
        throw std::invalid_argument(
            "coupled rigid-solid motion with angular-stop events is not supported yet");
    constraints::ConstraintSystem constraint_system(model);

    if (constraint_system.residual(initial) > options.constraint_displacement_tolerance)
        throw std::invalid_argument("initial gear configuration is inadmissible");

    for (const auto &row : constraint_system.jacobian)
        if (std::abs(constraint_system.row_velocity(row, initial)) >
            options.constraint_velocity_tolerance)
            throw std::invalid_argument("initial gear velocities are inadmissible");
    EvolutionResult result{initial, {}};

    if (duration == 0)
        return result;

    return numerics::integration::integrate(model, initial, duration, external, constraint_system,
                                            step, options);
}
}


EvolutionResult evolve(const PhysicalModel &model, const PhysicalState &state, double duration,
                       const definitions::ForceSystem &external, VelocityVerlet,
                       const EvolutionOptions &options) {
    return evolve_with_method(model, state, duration, external,
                              numerics::integration::velocity_verlet_step, options);
}


EvolutionResult evolve(const PhysicalModel &model, const PhysicalState &state, double duration,
                       const definitions::ForceSystem &external, SymplecticEuler,
                       const EvolutionOptions &options) {
    return evolve_with_method(model, state, duration, external,
                              numerics::integration::symplectic_euler_step, options);
}
}
