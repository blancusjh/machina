#include <mechanics/physics/kinematics/rigid_motion.hpp>
#include <mechanics/physics/observables/momentum.hpp>

namespace mechanics::observables {

Vec3 momentum(const PhysicalModel &model, const PhysicalState &state) {
    Vec3 momentum;
    for (const auto &motion : model.quantities_of_motion(state))
        momentum += motion.momentum();
    return momentum;
}


Vec3 angular_momentum(const PhysicalModel &model, const PhysicalState &state) {
    Vec3 momentum;

    const auto motions = model.quantities_of_motion(state);
    for (BodyId body = 1; body < model.bodies().size(); ++body) {
        const auto configuration = model.configuration(state, body);
        const auto &motion = motions[body];
        const auto centre =
            kinematics::RigidPlacement{model.body(body), configuration}.centre_of_mass_position();
        momentum += motion.angular_momentum() + math::cross(centre, motion.momentum());
    }

    return momentum;
}
}
