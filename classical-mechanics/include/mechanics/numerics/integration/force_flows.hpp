#pragma once

#include <mechanics/physics/definitions/force.hpp>
#include <mechanics/physics/evolution/result.hpp>
#include <mechanics/physics/model.hpp>

namespace mechanics::numerics::integration {

void viscous_flow(const PhysicalModel &model, PhysicalState &state, double duration,
                  EvolutionDiagnostics &diagnostics);


void impressed_flow(const PhysicalModel &model, PhysicalState &state, double duration,
                    const definitions::ForceSystem &external, EvolutionDiagnostics &diagnostics);
}
