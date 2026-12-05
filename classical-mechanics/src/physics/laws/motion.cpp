#include <mechanics/physics/laws/motion.hpp>

namespace mechanics::laws {

math::Vec3 dt_momentum(const definitions::Forces &forces, definitions::BodyId body) {
    math::Vec3 change;
    for (const auto *origin : {&forces.interaction(), &forces.reaction(), &forces.external()})
        for (const auto &force : origin->forces())
            if (force.body() == body)
                change += force.vector();
    return change;
}


math::Vec3 dt_angular_momentum(const definitions::Forces &forces, definitions::BodyId body,
                               math::Vec3 reference_point) {
    math::Vec3 change;
    for (const auto *origin : {&forces.interaction(), &forces.reaction(), &forces.external()}) {
        math::Vec3 contribution;
        for (const auto &force : origin->forces())
            if (force.body() == body)
                contribution += force.torque_about(reference_point);
        for (const auto &torque : origin->torques())
            if (torque.body() == body)
                contribution += torque.about(reference_point).vector();
        change += contribution;
    }
    return change;
}
}
