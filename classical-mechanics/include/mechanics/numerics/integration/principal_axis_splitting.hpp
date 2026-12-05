#pragma once

#include <mechanics/physics/model.hpp>

namespace mechanics::numerics::integration {

// Restricted free-rotation flow for one principal-axis Hamiltonian term.
double principal_axis_displacement(const RigidBody &body, const FreeBodyState &state, int axis,
                                   double duration);


void principal_axis_inertial_motion(const RigidBody &body, FreeBodyState &state, Vec3 axis,
                                    double angle);


enum class RotationSplitting { sequential, symmetric };


void principal_axis_rotation(const PhysicalModel &model, PhysicalState &state, int axis,
                             double duration);


void rigid_inertial_motion(const PhysicalModel &model, PhysicalState &state, double duration,
                           RotationSplitting splitting);

}
