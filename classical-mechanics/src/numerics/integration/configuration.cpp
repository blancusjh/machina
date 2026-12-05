#include <cmath>

#include <mechanics/numerics/certification/solid_sweep.hpp>
#include <mechanics/numerics/contact/active_set.hpp>
#include <mechanics/numerics/integration/configuration.hpp>
#include <mechanics/numerics/linear_systems/gaussian_elimination.hpp>
#include <mechanics/physics/constraints/nonpenetration.hpp>
#include <mechanics/physics/evolution/partial_flows.hpp>
#include <mechanics/physics/kinematics/rigid_motion.hpp>
#include <mechanics/physics/observables/momentum.hpp>

namespace mechanics::numerics::integration {

using constraints::ConstraintSystem;

namespace {

// Angular velocities below this threshold do not produce resolvable angular-stop events.
constexpr double stationary_angular_velocity = 1e-12;
// Bound simultaneous rigid-body motion before certifying the joint sweep.
constexpr double max_coupled_rotation_per_substep = .1;


// Implicit midpoint for the inertial Hamiltonian p^T M(q)^-1 p / 2.
// Only the method chooses this iteration; mass and inertia remain stored body properties.
void coupled_hinge_inertial_motion(const PhysicalModel &model, PhysicalState &state,
                                   double duration) {
    constexpr std::size_t max_midpoint_iterations = 64;
    constexpr double midpoint_relative_tolerance = 2e-13;
    constexpr double midpoint_angle_scale = 1;            // rad
    constexpr double midpoint_angular_velocity_scale = 1; // rad/s
    const auto initial = state;
    auto midpoint = state;
    const auto ids = model.hinged_body_ids();
    for (std::size_t iteration = 0; iteration < max_midpoint_iterations; ++iteration) {
        const auto velocities = model.angular_velocities(midpoint);
        const auto derivatives = evolution::dt_inertial_hinge_momentum(model, midpoint);
        auto next = midpoint;
        double error = 0;
        for (const auto body : ids) {
            const auto &start = initial.hinged(body);
            const double angle = start.angle() + duration * velocities[body] / 2;
            const double momentum = start.angular_momentum() + duration * derivatives[body] / 2;
            error = std::max(error, std::abs(angle - midpoint.hinged(body).angle()) /
                                        std::max(midpoint_angle_scale, std::abs(angle)));
            error = std::max(
                error, std::abs(momentum - midpoint.hinged(body).angular_momentum()) /
                           std::max(model.hinge_inertia(body) * midpoint_angular_velocity_scale,
                                    std::abs(momentum)));
            next.hinged(body) = {angle, momentum};
        }
        midpoint = std::move(next);
        if (error <= midpoint_relative_tolerance) {
            const auto velocities = model.angular_velocities(midpoint);
            const auto derivatives = evolution::dt_inertial_hinge_momentum(model, midpoint);
            for (const auto body : ids)
                state.hinged(body) = {initial.hinged(body).angle() + duration * velocities[body],
                                      initial.hinged(body).angular_momentum() +
                                          duration * derivatives[body]};
            return;
        }
    }
    throw std::runtime_error(
        "coupled hinge midpoint did not converge; reduce the integration step");
}


void coupled_constraint_motion(const PhysicalModel &model, PhysicalState &state,
                               ConstraintSystem &system, double duration,
                               const EvolutionOptions &options, EvolutionDiagnostics &diagnostics) {
    (void)diagnostics;
    const auto initial = state;
    system.update(initial);
    const auto initial_jacobian = system.jacobian;
    const auto response = model.hinge_response(initial);
    std::vector<double> multipliers(initial_jacobian.size());
    math::DenseMatrix directions(model.bodies().size(), initial_jacobian.size());
    for (std::size_t column = 0; column < initial_jacobian.size(); ++column)
        for (const auto a : model.hinged_body_ids())
            for (const auto b : model.hinged_body_ids())
                if (initial_jacobian[column][b] != 0 && response(a, b) != 0)
                    directions(a, column) += response(a, b) * initial_jacobian[column][b];
    constexpr double position_tolerance_fraction = .01;
    for (std::size_t iteration = 0; iteration < options.max_projection_iterations; ++iteration) {
        auto candidate = initial;
        for (std::size_t row = 0; row < multipliers.size(); ++row)
            for (const auto body : model.hinged_body_ids())
                candidate.hinged(body).set_angular_momentum(
                    candidate.hinged(body).angular_momentum() +
                    initial_jacobian[row][body] * multipliers[row]);
        coupled_hinge_inertial_motion(model, candidate, duration);
        auto values = system.update(candidate);
        double error = 0;
        for (const auto value : values)
            error = std::max(error, std::abs(value));
        if (error <= options.constraint_displacement_tolerance * position_tolerance_fraction) {

            state = std::move(candidate);
            return;
        }
        math::DenseMatrix normal_response(values.size(), values.size());
        for (std::size_t row = 0; row < values.size(); ++row)
            for (std::size_t column = 0; column < values.size(); ++column)
                for (const auto body : model.hinged_body_ids())
                    normal_response(row, column) +=
                        system.jacobian[row][body] * directions(body, column);
        for (auto &value : values)
            value = -value / duration;
        const auto correction =
            linear_systems::solve_linear_system(std::move(normal_response), values);
        for (std::size_t row = 0; row < multipliers.size(); ++row)
            multipliers[row] += correction[row];
    }
    throw std::runtime_error("coupled hinge position reactions did not converge");
}


void rotating_inertial_motion(const PhysicalModel &model, PhysicalState &state,
                              ConstraintSystem &constraint_system, double duration,
                              const EvolutionOptions &options, EvolutionDiagnostics &diagnostics) {
    double remaining = duration;

    for (std::size_t event = 0; remaining > 0; ++event) {
        if (event >= options.max_contact_iterations)
            throw std::runtime_error("contact event budget exhausted");
        contact::resolve_impacts(model, state, constraint_system, options, diagnostics);
        double travel = remaining;

        for (const auto &stop : model.angular_stops()) {
            const auto &body_state = state.hinged(stop.body());
            double angular_velocity = model.angular_velocities(state)[stop.body()];

            if (std::abs(angular_velocity) < stationary_angular_velocity)
                continue;
            double time_to_impact =
                ((angular_velocity > 0 ? stop.upper() : stop.lower()) - body_state.angle()) /
                angular_velocity;

            if (time_to_impact >= 0 && time_to_impact < travel)
                travel = time_to_impact;
        }
        auto before = model.solids().empty() ? PhysicalState{} : state;

        if (model.constant_hinge_mass_matrix()) {
            const auto velocities = model.angular_velocities(state);
            for (BodyId body : model.hinged_body_ids())
                state.hinged(body).set_angle(state.hinged(body).angle() +
                                             travel * velocities[body]);
        } else {
            coupled_constraint_motion(model, state, constraint_system, travel, options,
                                      diagnostics);
        }
        certification::verify_solid_sweep(model, before, state);
        remaining -= travel;

        if (travel == 0)
            throw std::runtime_error("contact motion made no progress");
    }
    contact::resolve_impacts(model, state, constraint_system, options, diagnostics);
}
}


void advance_configuration(const PhysicalModel &model, PhysicalState &state,
                           constraints::ConstraintSystem &constraint_system, double duration,
                           RotationSplitting splitting, const EvolutionOptions &options,
                           EvolutionDiagnostics &diagnostics) {
    if (!model.solids().empty())
        for (BodyId body : model.free_body_ids())
            if (duration * math::norm(kinematics::RigidMotion{model.body(body), state.free(body)}
                                          .angular_velocity()) >
                max_coupled_rotation_per_substep)
                throw SolidIntersection(
                    "Coupled solid rotation requires a smaller integration step");
    const auto initial_jacobian = constraint_system.jacobian;
    const auto initial_state = state;
    const auto initial_support = diagnostics.support_impulses.reaction;
    const auto before_momentum = observables::momentum(model, state);
    const auto before_angular_momentum = observables::angular_momentum(model, state);
    auto before_inertial_motion =
        model.solids().empty() || model.free_body_ids().empty() ? PhysicalState{} : state;
    rigid_inertial_motion(model, state, duration, splitting);
    rotating_inertial_motion(model, state, constraint_system, duration, options, diagnostics);

    if (!model.free_body_ids().empty())
        certification::verify_solid_sweep(model, before_inertial_motion, state);
    auto before_projection = model.solids().empty() ? PhysicalState{} : state;
    if (model.constant_hinge_mass_matrix())
        project_position(constraint_system, state, initial_jacobian, initial_state, duration,
                         options, diagnostics);
    certification::verify_solid_sweep(model, before_projection, state);
    diagnostics.support_impulses.reaction.momentum =
        initial_support.momentum + before_momentum - observables::momentum(model, state);
    diagnostics.support_impulses.reaction.angular_momentum =
        initial_support.angular_momentum + before_angular_momentum -
        observables::angular_momentum(model, state);
    project_momentum(constraint_system, state, diagnostics);
}

}
