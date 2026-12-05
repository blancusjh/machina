#pragma once

#include <cstddef>
#include <variant>
#include <vector>

#include <mechanics/math/algebra/tensor.hpp>
#include <mechanics/math/geometry/region.hpp>
#include <mechanics/physics/definitions/particle.hpp>

namespace mechanics::definitions {

using BodyId = std::size_t;
class DiscreteMatter;
class ContinuousMatter;
class Matter;


// The distribution of mass of a portion of matter, in its material frame.
class MassDistribution {
  public:
    MassDistribution(double mass, math::Vec3 centre_of_mass, math::Tensor3 inertia);

    double mass() const { return mass_; }
    math::Vec3 centre_of_mass() const { return centre_of_mass_; }
    const math::Tensor3 &inertia() const { return inertia_; } // about the centre of mass
    math::Tensor3 inertia_about(math::Vec3 reference_point) const;
    const math::SymmetricEigensystem &principal_axes() const { return principal_axes_; }

  private:
    double mass_;
    math::Vec3 centre_of_mass_;
    math::Tensor3 inertia_;
    math::SymmetricEigensystem principal_axes_;
};


// Matter as a finite nonempty aggregate of particles.
class DiscreteMatter {
  public:
    explicit DiscreteMatter(std::vector<Particle> particles);

    const std::vector<Particle> &particles() const { return particles_; }
    const MassDistribution &mass_distribution() const { return distribution_; }

  private:
    std::vector<Particle> particles_;
    MassDistribution distribution_;
};


// Matter as the continuous limit of an aggregate of particles:
// a region of space occupied with uniform density.
class ContinuousMatter {
  public:
    ContinuousMatter(math::Region region, double density);

    const math::Region &region() const { return region_; }
    double density() const { return density_; } // kg/m^3, explicitly declared material
    const MassDistribution &mass_distribution() const { return distribution_; }

  private:
    math::Region region_;
    double density_;
    MassDistribution distribution_;
};


// A nonempty aggregate of particles, or its continuous limit.
class Matter {
  public:
    Matter(DiscreteMatter particles);
    Matter(std::vector<Particle> particles);
    Matter(ContinuousMatter continuous_matter);

    const std::variant<DiscreteMatter, ContinuousMatter> &representation() const {
        return representation_;
    }
    const MassDistribution &mass_distribution() const;

  private:
    std::variant<DiscreteMatter, ContinuousMatter> representation_;
};
}
