#include <mechanics/numerics/integration/force_flows.hpp>
#include <mechanics/physics/evolution/partial_flows.hpp>
#include <mechanics/physics/interactions/interaction_forces.hpp>
#include <mechanics/physics/laws/motion.hpp>
#include <mechanics/physics/observables/momentum.hpp>

namespace mechanics::numerics::integration {

void viscous_flow(const PhysicalModel &model, PhysicalState &state, double duration,
                  EvolutionDiagnostics &diagnostics) {
    if (model.bearings().empty())
        return;
    const auto before_momentum = observables::momentum(model, state);
    const auto before_angular_momentum = observables::angular_momentum(model, state);
    const auto interaction_impulse = evolution::viscous_dissipation(model, state, duration);
    diagnostics.support_impulses.interaction.angular_momentum += interaction_impulse;
    diagnostics.support_impulses.reaction.momentum +=
        before_momentum - observables::momentum(model, state);
    diagnostics.support_impulses.reaction.angular_momentum +=
        before_angular_momentum - observables::angular_momentum(model, state) - interaction_impulse;
}


void impressed_flow(const PhysicalModel &model, PhysicalState &state, double duration,
                    const definitions::ForceSystem &external, EvolutionDiagnostics &diagnostics) {
    const definitions::Forces forces{
        interactions::interaction_forces(model, state,
                                         interactions::InteractionTerms::position_dependent),
        {},
        external};
    const auto before_momentum = observables::momentum(model, state);
    const auto before_angular_momentum = observables::angular_momentum(model, state);
    evolution::impressed_impulse(model, state, duration, forces);
    Vec3 applied_momentum, applied_angular_momentum;
    for (BodyId body = 1; body < model.bodies().size(); ++body) {
        applied_momentum += duration * laws::dt_momentum(forces, body);
        applied_angular_momentum += duration * laws::dt_angular_momentum(forces, body);
    }
    diagnostics.support_impulses.reaction.momentum +=
        applied_momentum + before_momentum - observables::momentum(model, state);
    diagnostics.support_impulses.reaction.angular_momentum +=
        applied_angular_momentum + before_angular_momentum -
        observables::angular_momentum(model, state);
    auto &support = diagnostics.support_impulses;
    support.interaction.momentum +=
        duration * laws::dt_momentum(definitions::Forces{forces.interaction()}, 0);
    support.interaction.angular_momentum +=
        duration * laws::dt_angular_momentum(definitions::Forces{forces.interaction()}, 0);
    support.external.momentum +=
        duration * laws::dt_momentum(definitions::Forces{{}, {}, forces.external()}, 0);
    support.external.angular_momentum +=
        duration * laws::dt_angular_momentum(definitions::Forces{{}, {}, forces.external()}, 0);
}
}
