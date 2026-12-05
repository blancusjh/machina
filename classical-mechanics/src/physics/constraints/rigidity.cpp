#include <cmath>
#include <stdexcept>
#include <utility>

#include <mechanics/physics/constraints/rigidity.hpp>

namespace mechanics::constraints {

Rigidity::Rigidity(definitions::DiscreteMatter matter) : matter_(std::move(matter)) {}


bool Rigidity::holds(const std::vector<math::Vec3> &particle_positions,
                     double distance_tolerance) const {
    const auto &particles = matter_.particles();
    if (particle_positions.size() != particles.size())
        throw std::invalid_argument("rigidity compares one position per particle");
    if (!(distance_tolerance >= 0))
        throw std::invalid_argument("a distance tolerance cannot be negative");

    for (std::size_t a = 0; a < particles.size(); ++a)
        for (std::size_t b = a + 1; b < particles.size(); ++b) {
            const double material_distance =
                math::norm(particles[a].position() - particles[b].position());
            const double placed_distance =
                math::norm(particle_positions[a] - particle_positions[b]);

            if (std::abs(placed_distance - material_distance) > distance_tolerance)
                return false;
        }

    return true;
}

}
