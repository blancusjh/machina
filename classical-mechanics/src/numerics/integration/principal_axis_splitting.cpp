#include <algorithm>
#include <cmath>
#include <stdexcept>

#include <mechanics/numerics/certification/solid_sweep.hpp>
#include <mechanics/numerics/integration/principal_axis_splitting.hpp>
#include <mechanics/physics/evolution/partial_flows.hpp>

namespace mechanics::numerics::integration {

namespace {

// Limit each certified rotation interval to a bounded angular displacement.
constexpr double max_rotation_per_sweep_interval = .1;
// Bound the work needed to certify a principal-axis subflow.
constexpr double max_rotation_intervals = 100000;

}


double principal_axis_displacement(const RigidBody &body, const FreeBodyState &state, int axis,
                                   double duration) {
    auto principal_orientation = state.orientation() * body.principal_axes().axes;
    auto local_momentum = principal_orientation.conjugate().rotate(state.angular_momentum());
    return duration * local_momentum[axis] / body.principal_inertia()[axis];
}


void principal_axis_inertial_motion(const RigidBody &body, FreeBodyState &state, Vec3 axis,
                                    double angle) {
    const auto centre_offset = body.centre_of_mass() - body.reference_point();
    const auto old_offset = state.orientation().rotate(centre_offset);
    const auto principal_axes = body.principal_axes().axes;
    const auto rotation = Quaternion::axis_angle(axis, angle);
    const auto orientation =
        (state.orientation() * principal_axes * rotation * principal_axes.conjugate()).normalized();
    if (math::dot(centre_offset, centre_offset) != 0)
        state.set_position(state.position() + old_offset - orientation.rotate(centre_offset));
    state.set_orientation(orientation);
}


void principal_axis_rotation(const PhysicalModel &model, PhysicalState &state, int axis,
                             double duration) {
    Vec3 axis_direction;
    axis_direction[axis] = 1;
    std::vector<double> angles(model.bodies().size());
    double count = 1;

    for (BodyId id : model.free_body_ids()) {
        const auto &body = model.body(id);
        const auto &body_state = state.free(id);
        double angle = principal_axis_displacement(body, body_state, axis, duration);
        angles[id] = angle;

        if (!model.solids().empty())
            count = std::max(count, std::ceil(std::abs(angle) / max_rotation_per_sweep_interval));
    }

    if (!std::isfinite(count) || count > max_rotation_intervals)
        throw std::runtime_error("solid rotation sweep budget exhausted");

    for (std::size_t interval = 0; interval < std::size_t(count); ++interval) {
        auto before = model.solids().empty() ? PhysicalState{} : state;

        for (BodyId id : model.free_body_ids()) {
            auto &body_state = state.free(id);

            if (angles[id] != 0)
                principal_axis_inertial_motion(model.body(id), body_state, axis_direction,
                                               angles[id] / count);
        }
        certification::verify_solid_sweep(model, before, state);
    }
}


void rigid_inertial_motion(const PhysicalModel &model, PhysicalState &state, double duration,
                           RotationSplitting splitting) {
    if (model.free_body_ids().empty())
        return;
    auto before = model.solids().empty() ? PhysicalState{} : state;

    for (BodyId body : model.free_body_ids()) {
        evolution::translational_inertial_motion(model.body(body), state.free(body), duration);
    }
    certification::verify_solid_sweep(model, before, state);

    if (splitting == RotationSplitting::symmetric) {
        principal_axis_rotation(model, state, 0, duration / 2);
        principal_axis_rotation(model, state, 1, duration / 2);
        principal_axis_rotation(model, state, 2, duration);
        principal_axis_rotation(model, state, 1, duration / 2);
        principal_axis_rotation(model, state, 0, duration / 2);
    } else
        for (int axis = 0; axis < 3; ++axis)
            principal_axis_rotation(model, state, axis, duration);
}

}
