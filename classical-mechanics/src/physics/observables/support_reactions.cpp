#include <mechanics/physics/observables/support_reactions.hpp>

namespace mechanics::observables {

definitions::Forces support_reactions(const EvolutionResult &result) {
    const double duration = result.diagnostics.duration;
    if (duration == 0)
        return {};
    const auto &support = result.diagnostics.support_impulses;

    return {{{{0, support.interaction.momentum / duration, {}}},
             {{0, support.interaction.angular_momentum / duration, {}}}},
            {{{0, support.reaction.momentum / duration, {}}},
             {{0, support.reaction.angular_momentum / duration, {}}}},
            {{{0, support.external.momentum / duration, {}}},
             {{0, support.external.angular_momentum / duration, {}}}}};
}
}
