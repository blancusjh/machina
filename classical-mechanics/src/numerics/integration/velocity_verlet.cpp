#include <mechanics/numerics/contact/active_set.hpp>
#include <mechanics/numerics/integration/configuration.hpp>
#include <mechanics/numerics/integration/force_flows.hpp>
#include <mechanics/numerics/integration/velocity_verlet.hpp>
#include <mechanics/physics/evolution/partial_flows.hpp>

namespace mechanics::numerics::integration {

void velocity_verlet_step(const PhysicalModel &model, PhysicalState &state,
                          const definitions::ForceSystem &external, double duration,
                          constraints::ConstraintSystem &constraint_system,
                          const EvolutionOptions &options, EvolutionDiagnostics &diagnostics) {
    viscous_flow(model, state, duration / 2, diagnostics);
    project_momentum(constraint_system, state, diagnostics);

    impressed_flow(model, state, duration / 2, external, diagnostics);
    project_momentum(constraint_system, state, diagnostics);

    advance_configuration(model, state, constraint_system, duration, RotationSplitting::symmetric,
                          options, diagnostics);

    impressed_flow(model, state, duration / 2, external, diagnostics);
    project_momentum(constraint_system, state, diagnostics);

    viscous_flow(model, state, duration / 2, diagnostics);
    project_momentum(constraint_system, state, diagnostics);
    contact::resolve_impacts(model, state, constraint_system, options, diagnostics);
}
}
