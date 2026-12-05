#include <cmath>

#include <mechanics/physics/evolution/partial_flows.hpp>
#include <mechanics/physics/kinematics/rigid_motion.hpp>
#include <mechanics/physics/laws/motion.hpp>
#include <mechanics/physics/observables/momentum.hpp>

namespace mechanics::evolution {

std::vector<double> dt_inertial_hinge_momentum(const PhysicalModel &model,
                                               const PhysicalState &state) {
    const auto velocities = model.angular_velocities(state);
    std::vector<double> derivatives(model.bodies().size());
    for (const auto body : model.hinged_body_ids()) {
        const auto jacobian = model.centre_velocity_jacobian(state, body);
        Vec3 centre_velocity;
        for (const auto &[coordinate, derivative] : jacobian)
            centre_velocity += velocities[coordinate] * derivative;
        for (const auto &[coordinate, derivative] : jacobian) {
            const auto axis =
                model.configuration(state, coordinate).orientation().rotate({0, 0, 1});
            derivatives[coordinate] += model.body(body).mass() * velocities[coordinate] *
                                       math::dot(centre_velocity, math::cross(axis, derivative));
        }
    }
    return derivatives;
}


void impressed_impulse(const PhysicalModel &model, PhysicalState &state, double duration,
                       const definitions::Forces &forces) {
    for (BodyId body = 0; body < state.bodies().size(); ++body) {
        if (std::holds_alternative<FreeBodyState>(state.body(body))) {
            auto *free = &state.free(body);
            free->set_momentum(free->momentum() + duration * laws::dt_momentum(forces, body));
            free->set_angular_momentum(
                free->angular_momentum() +
                duration * laws::dt_angular_momentum(
                               forces, body,
                               kinematics::RigidPlacement{model.body(body), free->configuration()}
                                   .centre_of_mass_position()));
        } else if (std::holds_alternative<HingedBodyState>(state.body(body))) {
            const auto configuration = model.configuration(state, body);
            const auto centre = kinematics::RigidPlacement{model.body(body), configuration}
                                    .centre_of_mass_position();
            const auto resultant = laws::dt_momentum(forces, body);
            const auto torque = laws::dt_angular_momentum(forces, body, centre);
            const auto axis = configuration.orientation().rotate({0, 0, 1});
            state.hinged(body).apply_angular_impulse(math::dot(axis, torque), duration);
            for (const auto &[coordinate, derivative] : model.centre_velocity_jacobian(state, body))
                state.hinged(coordinate)
                    .apply_angular_impulse(math::dot(resultant, derivative), duration);
        }
    }
}


Vec3 viscous_dissipation(const PhysicalModel &model, PhysicalState &state, double duration) {
    Vec3 support_angular_impulse;

    for (const auto &bearing : model.bearings()) {
        double momentum = state.hinged(bearing.body()).angular_momentum();
        const double before = momentum;
        const auto response = model.hinge_response(state);
        double coupled_velocity = 0;
        bool coupled = false;
        for (const auto body : model.hinged_body_ids())
            if (body != bearing.body()) {
                const double cross_response = response(bearing.body(), body);
                coupled = coupled || cross_response != 0;
                coupled_velocity += cross_response * state.hinged(body).angular_momentum();
            }
        if (!coupled)
            momentum *=
                std::exp(-duration * bearing.coefficient() / model.hinge_inertia(bearing.body()));
        else {
            const double inverse_inertia = response(bearing.body(), bearing.body());
            const double equilibrium = -coupled_velocity / inverse_inertia;
            momentum =
                equilibrium + (momentum - equilibrium) *
                                  std::exp(-duration * bearing.coefficient() * inverse_inertia);
        }
        state.hinged(bearing.body()).set_angular_momentum(momentum);
        support_angular_impulse +=
            (before - momentum) *
            model.configuration(state, bearing.body()).orientation().rotate({0, 0, 1});
    }

    return support_angular_impulse;
}


void translational_inertial_motion(const RigidBody &body, FreeBodyState &state, double duration) {
    state.set_position(state.position() +
                       (duration * kinematics::RigidMotion{body, state}.velocity()));
}


void inertial_motion(const RigidBody &body, HingedBodyState &state, double duration) {
    state.set_angle(state.angle() +
                    (duration * kinematics::HingedMotion{body, state}.angular_velocity()));
}
}
