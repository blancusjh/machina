#pragma once

#include <map>

#include <mechanics/physics/definitions/motion.hpp>
#include <mechanics/physics/definitions/rigid_body.hpp>
#include <mechanics/physics/state.hpp>

namespace mechanics::kinematics {

// A rigid body in a configuration: where each of its material points is.
class RigidPlacement {
  public:
    RigidPlacement(const definitions::RigidBody &body, definitions::Configuration configuration);
    RigidPlacement(const definitions::RigidBody &&body, definitions::Configuration) = delete;

    // The parametrization of rigidity: x = X + R (r − reference point).
    math::Vec3 point_position(math::Vec3 material_point) const;

    math::Vec3 centre_of_mass_position() const;

  private:
    const definitions::RigidBody &body_;
    definitions::Configuration configuration_;
};


// A rigid body in motion: its configuration and its quantity of motion at an instant.
// Angular momentum is taken about the centre of mass.
class RigidMotion {
  public:
    RigidMotion(const definitions::RigidBody &body, definitions::Configuration configuration,
                definitions::QuantityOfMotion motion);
    RigidMotion(const definitions::RigidBody &body, const FreeBodyState &state);
    RigidMotion(const definitions::RigidBody &&body, definitions::Configuration,
                definitions::QuantityOfMotion) = delete;
    RigidMotion(const definitions::RigidBody &&body, const FreeBodyState &) = delete;

    // The motion in which the reference point moves with reference_velocity and the body
    // turns with angular_velocity.
    static RigidMotion from_velocities(const definitions::RigidBody &body,
                                       definitions::Configuration configuration,
                                       math::Vec3 reference_velocity, math::Vec3 angular_velocity);

    const definitions::QuantityOfMotion &quantity_of_motion() const { return motion_; }

    math::Vec3 velocity() const; // of the centre of mass
    math::Vec3 angular_velocity() const;
    math::Vec3 reference_velocity() const; // of the reference point
    math::Vec3 point_velocity(math::Vec3 material_point) const;

  private:
    const definitions::RigidBody &body_;
    definitions::Configuration configuration_;
    definitions::QuantityOfMotion motion_;
};


// A rigid body turning on a hinge: its single coordinate and its angular momentum about the axis.
class HingedMotion {
  public:
    HingedMotion(const definitions::RigidBody &body, const HingedBodyState &state);
    HingedMotion(const definitions::RigidBody &&body, const HingedBodyState &) = delete;

    // The rate of the hinge angle when the support rests: angular momentum over the inertia
    // about the axis.
    double angular_velocity() const;

    // The rate of the hinge angle relative to a moving support, whose reference point moves
    // with reference_velocity and which turns with support_angular_velocity.
    double angular_velocity_relative_to_support(const definitions::Configuration &configuration,
                                                math::Vec3 reference_velocity,
                                                math::Vec3 support_angular_velocity) const;

  private:
    const definitions::RigidBody &body_;
    HingedBodyState state_;
};


// The parametrization of a hinge: the configuration of a body turned by an angle about an axis
// fixed in its support. The body's material z axis lies on the hinge axis.
definitions::Configuration configuration_about_axis(double angle, math::Vec3 axis,
                                                    math::Vec3 axis_point,
                                                    const definitions::Configuration &support,
                                                    math::Vec3 support_reference_point);


// A point attached to a hinged body, possibly carried by another hinged body.
struct PointAttachment {
    BodyId body{};
    Vec3 centre;
    BodyId carrier{0};
    Vec3 local;
};


Vec3 point_position(const std::map<BodyId, PointAttachment> &attachments,
                    const PhysicalState &state, BodyId body);

}


namespace mechanics {

using kinematics::point_position;

}
