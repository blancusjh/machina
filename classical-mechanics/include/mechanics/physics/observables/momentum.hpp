#pragma once

#include <mechanics/physics/model.hpp>
#include <mechanics/physics/state.hpp>

namespace mechanics::observables {

Vec3 momentum(const PhysicalModel &model, const PhysicalState &state);


// The angular momentum of all moving matter about the world origin.
Vec3 angular_momentum(const PhysicalModel &model, const PhysicalState &state);
}


namespace mechanics {

using observables::momentum;
using observables::angular_momentum;


}
