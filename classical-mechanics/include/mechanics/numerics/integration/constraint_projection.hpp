#pragma once

#include <mechanics/numerics/integration/options.hpp>
#include <mechanics/physics/constraints/system.hpp>
#include <mechanics/physics/evolution/result.hpp>

namespace mechanics::numerics::integration {

std::vector<double> constraint_impulses(const constraints::ConstraintSystem &system,
                                        const PhysicalState &state,
                                        const std::vector<constraints::ConstraintRow> &rows,
                                        const std::vector<double> &velocity_changes);


void project_momentum(const constraints::ConstraintSystem &system, PhysicalState &state,
                      EvolutionDiagnostics &diagnostics);


void project_position(constraints::ConstraintSystem &system, PhysicalState &state,
                      const std::vector<constraints::ConstraintRow> &initial_jacobian,
                      const PhysicalState &initial_state, double duration,
                      const EvolutionOptions &options, EvolutionDiagnostics &diagnostics);
}
