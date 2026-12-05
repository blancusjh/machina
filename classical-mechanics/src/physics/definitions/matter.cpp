#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

#include <mechanics/math/geometry/moments.hpp>
#include <mechanics/physics/definitions/matter.hpp>

namespace mechanics::definitions {

MassDistribution::MassDistribution(double mass, math::Vec3 centre_of_mass, math::Tensor3 inertia)
    : mass_(mass), centre_of_mass_(centre_of_mass), inertia_(inertia) {
    if (!(mass > 0) || !std::isfinite(mass) || !math::finite(centre_of_mass))
        throw std::invalid_argument("matter must have representable mass and centre of mass");
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            if (!std::isfinite(inertia(i, j)))
                throw std::invalid_argument("matter must have representable inertia");

    constexpr double inertia_relative_roundoff = 64 * std::numeric_limits<double>::epsilon();
    const double scale =
        std::max({std::abs(inertia(0, 0)), std::abs(inertia(1, 1)), std::abs(inertia(2, 2))});
    const double roundoff = inertia_relative_roundoff * scale;
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = i + 1; j < 3; ++j)
            if (std::abs(inertia(i, j) - inertia(j, i)) > roundoff)
                throw std::invalid_argument("inertia must be symmetric");
    principal_axes_ = math::eigensystem(inertia);
    const auto moments = principal_axes_.values;
    if (!math::finite(moments) || moments.x < -roundoff || moments.y < -roundoff ||
        moments.z < -roundoff || moments.x > moments.y + moments.z + roundoff ||
        moments.y > moments.x + moments.z + roundoff ||
        moments.z > moments.x + moments.y + roundoff)
        throw std::invalid_argument("inertia must be a physical mass distribution");
}


math::Tensor3 MassDistribution::inertia_about(math::Vec3 reference_point) const {
    if (!math::finite(reference_point))
        throw std::invalid_argument("inertia requires a finite reference point");
    const auto offset = centre_of_mass_ - reference_point;
    return inertia_ +
           mass_ * (math::dot(offset, offset) * math::identity() - math::outer(offset, offset));
}


DiscreteMatter::DiscreteMatter(std::vector<Particle> particles)
    : particles_(std::move(particles)), distribution_([this] {
          if (particles_.empty())
              throw std::invalid_argument("discrete matter requires at least one particle");
          double mass = 0;
          math::Vec3 first;
          for (const auto &particle : particles_) {
              mass += particle.mass();
              first += particle.mass() * particle.position();
          }
          const auto centre = first / mass;

          math::Tensor3 inertia;
          for (const auto &particle : particles_) {
              const auto offset = particle.position() - centre;
              inertia = inertia + particle.mass() * (math::dot(offset, offset) * math::identity() -
                                                     math::outer(offset, offset));
          }
          return MassDistribution{mass, centre, inertia};
      }()) {}


ContinuousMatter::ContinuousMatter(math::Region region, double density)
    : region_(std::move(region)), density_(density), distribution_([this] {
          if (!(density_ > 0) || !std::isfinite(density_))
              throw std::invalid_argument("continuous matter requires positive finite density");
          const auto integral = math::moments(region_);
          const auto centre = integral.first / integral.volume;
          const auto centred_second =
              integral.second - integral.volume * math::outer(centre, centre);
          return MassDistribution{
              density_ * integral.volume, centre,
              density_ * (math::trace(centred_second) * math::identity() - centred_second)};
      }()) {}


Matter::Matter(DiscreteMatter particles) : representation_(std::move(particles)) {}


Matter::Matter(std::vector<Particle> particles) : Matter(DiscreteMatter{std::move(particles)}) {}


Matter::Matter(ContinuousMatter continuous_matter)
    : representation_(std::move(continuous_matter)) {}


const MassDistribution &Matter::mass_distribution() const {
    return std::visit(
        [](const auto &matter) -> const MassDistribution & {
            return matter.mass_distribution();
        },
        representation_);
}
}
