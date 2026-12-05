#pragma once

#include <mechanics/physics/model.hpp>
#include <mechanics/physics/state.hpp>

namespace mechanics::observables {

double kinetic_energy(const PhysicalModel &model, const PhysicalState &state);


double potential_energy(const PhysicalModel &model, const PhysicalState &state);


double total_energy(const PhysicalModel &model, const PhysicalState &state);


}


namespace mechanics {

using observables::kinetic_energy;
using observables::potential_energy;
using observables::total_energy;


}
