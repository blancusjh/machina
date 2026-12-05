#pragma once

#include <mechanics/numerics/integration/constraint_projection.hpp>
#include <mechanics/numerics/integration/principal_axis_splitting.hpp>
#include <mechanics/physics/evolution/result.hpp>

namespace mechanics::numerics::integration {

void advance_configuration(const PhysicalModel &model, PhysicalState &state,
                           constraints::ConstraintSystem &constraint_system, double duration,
                           RotationSplitting splitting, const EvolutionOptions &options,
                           EvolutionDiagnostics &diagnostics);

}
