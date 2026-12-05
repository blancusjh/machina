#pragma once

#include <mechanics/physics/model.hpp>

namespace mechanics::numerics::certification {

// Certify the whole swept configuration, including unwrapped rotor angles.
// Any uncertain interval fails closed rather than accepting penetration.
void verify_solid_sweep(const PhysicalModel &, const PhysicalState &, const PhysicalState &);


}
