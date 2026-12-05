#pragma once

#include <vector>

#include <mechanics/physics/definitions/matter.hpp>

namespace mechanics::constraints {

// Rigidity: the distances between the particles of a body do not change.
class Rigidity {
  public:
    explicit Rigidity(definitions::DiscreteMatter matter);

    // Whether placing the particles at these world positions, in the order of the matter,
    // keeps every distance between them within a tolerance in metres.
    bool holds(const std::vector<math::Vec3> &particle_positions, double distance_tolerance) const;

  private:
    definitions::DiscreteMatter matter_;
};

}
