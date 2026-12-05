#include <cmath>
#include <stdexcept>

#include <mechanics/physics/constraints/pin_and_slot.hpp>

namespace mechanics::constraints {

PinAndSlot::PinAndSlot(BodyId pin, BodyId slot, BodyId carrier, double pin_radius,
                       double centre_distance, double offset_direction)
    : pin_(pin), slot_(slot), carrier_(carrier), pin_radius_(pin_radius),
      centre_distance_(centre_distance), offset_direction_(offset_direction) {
    if (pin == slot || carrier == pin || carrier == slot || !(pin_radius > 0) ||
        !std::isfinite(pin_radius) || !std::isfinite(centre_distance) || centre_distance < 0 ||
        centre_distance >= pin_radius || !std::isfinite(offset_direction))
        throw std::invalid_argument(
            "a pin-and-slot requires distinct bodies and a finite rotating-branch geometry");
}


PinAndSlotEquation equation(const PinAndSlot &coupling, const PhysicalState &state) {
    double carrier = coupling.carrier() != 0 ? state.hinged(coupling.carrier()).angle() : 0;
    double pin = state.hinged(coupling.pin()).angle() - carrier;
    double slot = state.hinged(coupling.slot()).angle() - carrier;
    double relative_angle = pin - coupling.offset_direction();
    double eccentricity = coupling.centre_distance() / coupling.pin_radius();

    // The angle is unwrapped; its bounded eccentric correction is periodic.
    double correction = std::atan2(eccentricity * std::sin(relative_angle),
                                   1 - eccentricity * std::cos(relative_angle));
    double derivative =
        (1 - eccentricity * std::cos(relative_angle)) /
        (1 - 2 * eccentricity * std::cos(relative_angle) + eccentricity * eccentricity);

    return {coupling.pin_radius() * (slot - pin - correction), -coupling.pin_radius() * derivative,
            coupling.pin_radius(), coupling.pin_radius() * (derivative - 1)};
}

}
