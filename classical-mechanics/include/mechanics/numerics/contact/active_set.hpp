#pragma once

#include <mechanics/numerics/integration/options.hpp>
#include <mechanics/physics/constraints/system.hpp>
#include <mechanics/physics/evolution/result.hpp>

namespace mechanics::numerics::contact {

void resolve_impacts(const PhysicalModel &model, PhysicalState &state,
                     const constraints::ConstraintSystem &constraint_system,
                     const EvolutionOptions &options, EvolutionDiagnostics &diagnostics);

}
