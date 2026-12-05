#pragma once

#include <stdexcept>

#include <mechanics/physics/definitions/solid.hpp>
#include <mechanics/physics/state.hpp>

namespace mechanics {

class PhysicalModel;
}


namespace mechanics::constraints {

class SolidIntersection : public std::runtime_error {
  public:
    explicit SolidIntersection(const std::string &message) : std::runtime_error(message) {}
};


// Also used by the numerical sweep with a conservative motion allowance.
bool solid_pair_separated(const Solid &, const Solid &, const PhysicalState &,
                          double allowance = 0);


bool solid_pair_axially_separated(const Solid &, const Solid &);


bool solid_pair_radially_separated(const Solid &, const Solid &);


bool solid_pair_sweep_separated(const Solid &, const Solid &, const PhysicalState &midpoint,
                                const PhysicalState &from, const PhysicalState &to);


}


namespace mechanics {

using constraints::SolidIntersection;
using constraints::solid_pair_separated;
using constraints::solid_pair_axially_separated;
using constraints::solid_pair_radially_separated;
using constraints::solid_pair_sweep_separated;


}
