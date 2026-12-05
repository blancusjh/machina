#include <stdexcept>

#include <mechanics/physics/kinematics/rigid_motion.hpp>

namespace mechanics::kinematics {

RigidPlacement::RigidPlacement(const definitions::RigidBody &body,
                               definitions::Configuration configuration)
    : body_(body), configuration_(configuration) {}


math::Vec3 RigidPlacement::point_position(math::Vec3 material_point) const {
    return configuration_.position() +
           configuration_.orientation().rotate(material_point - body_.reference_point());
}


math::Vec3 RigidPlacement::centre_of_mass_position() const {
    return point_position(body_.centre_of_mass());
}


RigidMotion::RigidMotion(const definitions::RigidBody &body,
                         definitions::Configuration configuration,
                         definitions::QuantityOfMotion motion)
    : body_(body), configuration_(configuration), motion_(motion) {}


RigidMotion::RigidMotion(const definitions::RigidBody &body, const FreeBodyState &state)
    : RigidMotion(body, state.configuration(), state.motion()) {}


RigidMotion RigidMotion::from_velocities(const definitions::RigidBody &body,
                                         definitions::Configuration configuration,
                                         math::Vec3 reference_velocity,
                                         math::Vec3 angular_velocity) {
    const auto orientation = configuration.orientation();
    const auto offset = orientation.rotate(body.centre_of_mass() - body.reference_point());
    const auto material_rotation = orientation.conjugate().rotate(angular_velocity);

    const auto momentum =
        body.mass() * (reference_velocity + math::cross(angular_velocity, offset));
    const auto centre_angular_momentum =
        orientation.rotate(body.mass_distribution().inertia() * material_rotation);

    return {body, configuration, {momentum, centre_angular_momentum}};
}


math::Vec3 RigidMotion::velocity() const {
    return motion_.momentum() / body_.mass();
}


// Euler's relation in principal axes: each principal component of the angular momentum
// divided by its principal moment.
math::Vec3 RigidMotion::angular_velocity() const {
    const auto principal_orientation = configuration_.orientation() * body_.principal_axes().axes;
    const auto principal_momentum =
        principal_orientation.conjugate().rotate(motion_.angular_momentum());
    const auto moments = body_.principal_inertia();

    return principal_orientation.rotate({principal_momentum.x / moments.x,
                                         principal_momentum.y / moments.y,
                                         principal_momentum.z / moments.z});
}


math::Vec3 RigidMotion::reference_velocity() const {
    const auto offset =
        configuration_.orientation().rotate(body_.centre_of_mass() - body_.reference_point());
    return velocity() - math::cross(angular_velocity(), offset);
}


math::Vec3 RigidMotion::point_velocity(math::Vec3 material_point) const {
    const auto offset =
        configuration_.orientation().rotate(material_point - body_.centre_of_mass());
    return velocity() + math::cross(angular_velocity(), offset);
}


HingedMotion::HingedMotion(const definitions::RigidBody &body, const HingedBodyState &state)
    : body_(body), state_(state) {}


double HingedMotion::angular_velocity() const {
    return state_.angular_momentum() / body_.inertia()(2, 2);
}


// Project L_P = I_P ω + m (C − P) × v_P on the hinge axis. The support supplies its own
// motion; the remaining angular velocity is relative to it.
double
HingedMotion::angular_velocity_relative_to_support(const definitions::Configuration &configuration,
                                                   math::Vec3 reference_velocity,
                                                   math::Vec3 support_angular_velocity) const {
    if (!math::finite(reference_velocity) || !math::finite(support_angular_velocity))
        throw std::invalid_argument("hinge support velocities must be finite");

    const auto orientation = configuration.orientation();
    const auto axis = orientation.rotate({0, 0, 1});
    const auto centre_offset = orientation.rotate(body_.centre_of_mass() - body_.reference_point());
    const auto support_momentum =
        orientation.rotate(body_.inertia() *
                           orientation.conjugate().rotate(support_angular_velocity)) +
        body_.mass() * math::cross(centre_offset, reference_velocity);

    return (state_.angular_momentum() - math::dot(axis, support_momentum)) / body_.inertia()(2, 2);
}


definitions::Configuration configuration_about_axis(double angle, math::Vec3 axis,
                                                    math::Vec3 axis_point,
                                                    const definitions::Configuration &support,
                                                    math::Vec3 support_reference_point) {
    const auto axis_orientation = math::Quaternion::from_z_axis(axis);
    const auto rotation = math::Quaternion::axis_angle({0, 0, 1}, angle);

    return {support.position() + support.orientation().rotate(axis_point - support_reference_point),
            (support.orientation() * axis_orientation * rotation).normalized()};
}


Vec3 point_position(const std::map<BodyId, PointAttachment> &attachments,
                    const PhysicalState &state, BodyId body) {
    const auto &mount = attachments.at(body);

    if (mount.carrier == 0)
        return mount.centre;
    const auto &parent = attachments.at(mount.carrier);

    if (parent.carrier != 0)
        throw std::invalid_argument("nested orbiting attachments need a multibody position model");

    return parent.centre + Quaternion::axis_angle({0, 0, 1}, state.hinged(mount.carrier).angle())
                               .rotate(mount.local);
}

}
