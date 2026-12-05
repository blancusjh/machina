#pragma once

#include <mechanics/physics/definitions/force.hpp>
#include <mechanics/physics/model.hpp>

namespace mechanics::evolution {

// The inertial change of conjugate hinge momentum from moving-reference coupling.
std::vector<double> dt_inertial_hinge_momentum(const PhysicalModel &model,
                                               const PhysicalState &state);


// Fixed configuration: integrate the Newton-Euler momentum derivatives.
void impressed_impulse(const PhysicalModel &model, PhysicalState &state, double duration,
                       const definitions::Forces &forces);


// Exact exponential momentum decay for the specified viscous bearings.
Vec3 viscous_dissipation(const PhysicalModel &model, PhysicalState &state, double duration);


// Lex I: translation and prescribed-axis rotation at constant momentum.
void translational_inertial_motion(const RigidBody &body, FreeBodyState &state, double duration);


void inertial_motion(const RigidBody &body, HingedBodyState &state, double duration);
}
