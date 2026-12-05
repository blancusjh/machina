#pragma once

#include <vector>

#include <mechanics/math/geometry/line.hpp>
#include <mechanics/physics/definitions/matter.hpp>

namespace mechanics::definitions {

// Def. IV: an impressed force is an action exerted on a body at a point.
class Force {
  public:
    Force(BodyId body, math::Vec3 force_vector, math::Vec3 point_of_application);

    BodyId body() const { return body_; }
    math::Vec3 vector() const { return vector_; } // N, world frame
    math::Vec3 point_of_application() const { return point_of_application_; } // m, world frame
    double magnitude() const;

    // The line through the point of application, along the force vector.
    // A zero force has no line of action.
    math::Line line_of_action() const;

    // The torque of this force about a point: (point_of_application − point) × vector.
    math::Vec3 torque_about(math::Vec3 point) const;

    // The component along an oriented axis of the torque about a point on that axis.
    double torque_about(const math::Line &axis) const;

  private:
    BodyId body_;
    math::Vec3 vector_;
    math::Vec3 point_of_application_;
};


// A torque on a body, measured about a specified world-frame point.
class Torque {
  public:
    Torque(BodyId body, math::Vec3 torque_vector, math::Vec3 reference_point);

    BodyId body() const { return body_; }
    math::Vec3 vector() const { return vector_; } // N m, world frame
    math::Vec3 reference_point() const { return reference_point_; } // m, world frame
    double magnitude() const;

    // Transfer with the resultant accompanying this torque:
    // τ_P = τ_Q + (Q − P) × R. Direct turning actions have zero resultant.
    Torque about(math::Vec3 reference_point, math::Vec3 resultant_force = {}) const;

  private:
    BodyId body_;
    math::Vec3 vector_;
    math::Vec3 reference_point_;
};


// A system of forces and torques acting on the bodies of a system.
class ForceSystem {
  public:
    ForceSystem(std::vector<Force> forces = {}, std::vector<Torque> torques = {});

    const std::vector<Force> &forces() const { return forces_; }
    const std::vector<Torque> &torques() const { return torques_; }
    void add(Force force);
    void add(Torque torque);

  private:
    std::vector<Force> forces_;
    std::vector<Torque> torques_;
};


// Forces classified by how they arise. Interaction and reaction are both forces between
// parts of the system; external forces are imposed from outside it.
class Forces {
  public:
    Forces(ForceSystem interaction = {}, ForceSystem reaction = {}, ForceSystem external = {});

    const ForceSystem &interaction() const { return interaction_; }
    const ForceSystem &reaction() const { return reaction_; }
    const ForceSystem &external() const { return external_; }

  private:
    ForceSystem interaction_; // determined by interaction laws from the system's variables
    ForceSystem reaction_;    // determined by the constraints
    ForceSystem external_;    // imposed on the system, not through an interaction law
};
}
