#include <mechanics/physics/kinematics/rigid_motion.hpp>
#include <mechanics/physics/observables/energy.hpp>
#include <mechanics/physics/observables/momentum.hpp>

namespace mechanics::observables {

double kinetic_energy(const PhysicalModel &model, const PhysicalState &state) {
    double energy = 0;

    const auto angular_velocities = model.angular_velocities(state);
    for (BodyId i : model.hinged_body_ids()) {
        auto momentum = state.hinged(i).angular_momentum();
        energy += 0.5 * momentum * angular_velocities[i];
    }

    for (BodyId i : model.free_body_ids()) {
        const auto &body_state = state.free(i);
        energy +=
            0.5 * math::dot(body_state.momentum(), body_state.momentum()) / model.body(i).mass();
        energy +=
            0.5 * math::dot(body_state.angular_momentum(),
                            kinematics::RigidMotion{model.body(i), body_state}.angular_velocity());
    }

    return energy;
}


double potential_energy(const PhysicalModel &model, const PhysicalState &state) {
    double energy = 0;

    for (BodyId i = 0; i < model.bodies().size(); ++i)
        energy -= model.body(i).mass() *
                  math::dot(model.gravity().acceleration(),
                            kinematics::RigidPlacement{model.body(i), model.configuration(state, i)}
                                .centre_of_mass_position());

    for (const auto &spring : model.springs()) {
        double deformation = spring_deformation(spring, state);
        energy += 0.5 * spring.stiffness() * deformation * deformation;
    }

    return energy;
}


double total_energy(const PhysicalModel &model, const PhysicalState &state) {
    return kinetic_energy(model, state) + potential_energy(model, state);
}


}
