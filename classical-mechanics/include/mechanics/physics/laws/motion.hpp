#pragma once

#include <mechanics/physics/definitions/force.hpp>

namespace mechanics::laws {

// Lex II: the change of a body's momentum equals the sum of the forces acting on it.
math::Vec3 dt_momentum(const definitions::Forces &forces, definitions::BodyId body);


// Euler II: the change of angular momentum about a point that is stationary, or is the centre
// of mass, equals the sum of the applied torques and the torques of the forces, all taken
// about that point.
math::Vec3 dt_angular_momentum(const definitions::Forces &forces, definitions::BodyId body,
                               math::Vec3 reference_point = {});
}
