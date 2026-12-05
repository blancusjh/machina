#include <cmath>
#include <stdexcept>

#include <mechanics/physics/interactions/viscous_bearing.hpp>
#include <mechanics/physics/kinematics/rigid_motion.hpp>
#include <mechanics/physics/observables/momentum.hpp>

namespace mechanics::interactions {

ViscousBearing::ViscousBearing(BodyId body, double coefficient, BodyId reference)
    : body_(body), coefficient_(coefficient), reference_(reference) {
    if (body == reference || !std::isfinite(coefficient) || coefficient < 0)
        throw std::invalid_argument(
            "a viscous bearing requires distinct bodies and a finite nonnegative coefficient");
}


double bearing_torque(const ViscousBearing &bearing, double relative_angular_velocity) {
    return -bearing.coefficient() * relative_angular_velocity;
}
}
