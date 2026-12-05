#include <cmath>
#include <stdexcept>

#include <mechanics/physics/definitions/particle.hpp>

namespace mechanics::definitions {

Particle::Particle(double mass, math::Vec3 position) : mass_(mass), position_(position) {
    if (!(mass > 0) || !std::isfinite(mass))
        throw std::invalid_argument("a particle requires positive finite mass");
    if (!math::finite(position))
        throw std::invalid_argument("a particle requires a finite material position");
}


math::Vec3 Particle::momentum(math::Vec3 velocity) const {
    if (!math::finite(velocity))
        throw std::invalid_argument("particle velocity must be finite");
    return mass_ * velocity;
}


math::Vec3 Particle::angular_momentum(math::Vec3 velocity, math::Vec3 reference_point) const {
    if (!math::finite(reference_point))
        throw std::invalid_argument("angular momentum requires a finite reference point");
    return math::cross(position_ - reference_point, momentum(velocity));
}

}
