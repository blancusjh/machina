#pragma once

#include <mechanics/numerics/integration/symplectic_euler.hpp>
#include <mechanics/numerics/integration/velocity_verlet.hpp>

namespace mechanics::evolution {

// T_duration maps an admissible initial state to the state at time + duration.
// Preconditions: finite data, compatible constraints and supported interactions.
// Inputs remain constant over the interval. Success certifies every swept solid
// and returns an admissible state; failure throws and leaves the input unchanged.
EvolutionResult evolve(const PhysicalModel &model, const PhysicalState &state, double duration,
                       const definitions::ForceSystem &external = {}, VelocityVerlet method = {},
                       const EvolutionOptions &options = {});


EvolutionResult evolve(const PhysicalModel &model, const PhysicalState &state, double duration,
                       const definitions::ForceSystem &external, SymplecticEuler method,
                       const EvolutionOptions &options = {});
}

namespace mechanics {

using evolution::evolve;

}
