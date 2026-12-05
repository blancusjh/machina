#pragma once

#include <vector>

namespace mechanics::constraints {

using ConstraintRow = std::vector<double>;


// C(q) = 0 and its derivatives with respect to each prescribed-axis angle.
struct ConstraintEquation {
    double value{};
    ConstraintRow jacobian;
};


// A multiplier produces torque J_k * lambda on rotor k.
// For a gear, C has units of length and lambda is the tangential tooth force.
inline double reaction_torque(double jacobian_component, double multiplier) {
    return jacobian_component * multiplier;
}


}
