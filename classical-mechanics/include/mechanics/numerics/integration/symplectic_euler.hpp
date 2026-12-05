#pragma once

#include <mechanics/numerics/integration/step_control.hpp>

namespace mechanics::numerics::integration {

struct SymplecticEuler {};


void symplectic_euler_step(const PhysicalModel &model, PhysicalState &state,
                           const definitions::ForceSystem &external, double duration,
                           constraints::ConstraintSystem &constraint_system,
                           const EvolutionOptions &options, EvolutionDiagnostics &diagnostics);
}

namespace mechanics {

using numerics::integration::SymplecticEuler;

}
