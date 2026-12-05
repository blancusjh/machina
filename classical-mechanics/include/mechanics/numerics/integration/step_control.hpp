#pragma once

#include <mechanics/numerics/integration/options.hpp>
#include <mechanics/physics/constraints/system.hpp>
#include <mechanics/physics/definitions/force.hpp>
#include <mechanics/physics/evolution/result.hpp>

namespace mechanics::numerics::integration {

struct SubstepPlan {
    std::size_t count;
    double duration;
};


// The step callback composes physical partial flows with numerical corrections.
using IntegrationStep = void (*)(const PhysicalModel &, PhysicalState &,
                                 const definitions::ForceSystem &, double,
                                 constraints::ConstraintSystem &, const EvolutionOptions &,
                                 EvolutionDiagnostics &);


SubstepPlan plan_substeps(const PhysicalModel &model, const PhysicalState &initial, double duration,
                          const EvolutionOptions &options);


EvolutionResult integrate(const PhysicalModel &model, const PhysicalState &initial, double duration,
                          const definitions::ForceSystem &external,
                          constraints::ConstraintSystem &constraint_system, IntegrationStep step,
                          const EvolutionOptions &options);
}
