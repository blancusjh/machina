#include <cmath>
#include <stdexcept>

#include <mechanics/physics/interactions/torsional_spring.hpp>

namespace mechanics::interactions {

TorsionalSpring::TorsionalSpring(BodyId body, BodyId reference, double stiffness, double rest_angle)
    : body_(body), reference_(reference), stiffness_(stiffness), rest_angle_(rest_angle) {
    if (body == reference || !std::isfinite(stiffness) || stiffness < 0 ||
        !std::isfinite(rest_angle))
        throw std::invalid_argument("a torsional spring requires distinct bodies, nonnegative "
                                    "stiffness and finite rest angle");
}


double spring_deformation(const TorsionalSpring &spring, const PhysicalState &state) {
    double deformation = state.hinged(spring.body()).angle() - spring.rest_angle();

    if (spring.reference() != 0)
        deformation -= state.hinged(spring.reference()).angle();

    return deformation;
}


double spring_torque(const TorsionalSpring &spring, const PhysicalState &state) {
    return -spring.stiffness() * spring_deformation(spring, state);
}


}
