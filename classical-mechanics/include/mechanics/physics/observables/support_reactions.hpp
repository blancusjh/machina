#pragma once

#include <mechanics/physics/definitions/force.hpp>
#include <mechanics/physics/evolution/result.hpp>

namespace mechanics::observables {

// Mean loads on the fixed frame over the evolution interval, retaining origins.
// Diagnostics also expose the impulse itself, including instantaneous impacts.
definitions::Forces support_reactions(const EvolutionResult &result);
}


namespace mechanics {

using observables::support_reactions;

}
