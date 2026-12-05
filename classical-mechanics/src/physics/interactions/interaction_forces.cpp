#include <map>

#include <mechanics/physics/interactions/interaction_forces.hpp>
#include <mechanics/physics/kinematics/rigid_motion.hpp>

namespace mechanics::interactions {

namespace {

// The torques impressed on each body by the interaction laws, summed per body.
class ImpressedTorques {
  public:
    void impress(BodyId body, Vec3 torque_vector) {
        const auto [entry, first] = torques_.try_emplace(body, torque_vector);
        if (!first)
            entry->second += torque_vector;
    }

    void add_to(definitions::ForceSystem &forces) const {
        for (const auto &[body, torque_vector] : torques_)
            forces.add(definitions::Torque{body, torque_vector, {}});
    }

  private:
    std::map<BodyId, Vec3> torques_;
};

}


definitions::ForceSystem interaction_forces(const PhysicalModel &model, const PhysicalState &state,
                                            InteractionTerms terms) {
    definitions::ForceSystem forces;
    for (BodyId body = 0; body < model.bodies().size(); ++body)
        forces.add(definitions::Force{
            body, gravitational_force(model.gravity(), model.body(body)),
            kinematics::RigidPlacement{model.body(body), model.configuration(state, body)}
                .centre_of_mass_position()});

    ImpressedTorques torques;

    for (const auto &spring : model.springs()) {
        const double torque = spring_torque(spring, state);
        const auto torque_vector =
            torque * model.configuration(state, spring.body()).orientation().rotate({0, 0, 1});
        torques.impress(spring.body(), torque_vector);
        torques.impress(spring.reference(), -1 * torque_vector);
    }

    if (terms == InteractionTerms::all)
        for (const auto &bearing : model.bearings()) {
            const double torque =
                bearing_torque(bearing, model.angular_velocities(state)[bearing.body()]);
            const auto torque_vector =
                torque * model.configuration(state, bearing.body()).orientation().rotate({0, 0, 1});
            torques.impress(bearing.body(), torque_vector);
            torques.impress(bearing.reference(), -1 * torque_vector);
        }

    torques.add_to(forces);
    return forces;
}
}
