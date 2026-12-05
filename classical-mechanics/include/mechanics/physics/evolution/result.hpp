#pragma once

#include <mechanics/physics/state.hpp>

namespace mechanics::evolution {

struct BodyImpulse {
    Vec3 momentum;
    Vec3 angular_momentum;
};


struct SupportImpulses {
    BodyImpulse interaction;
    BodyImpulse reaction;
    BodyImpulse external;
};


struct EvolutionDiagnostics {
    SupportImpulses support_impulses;
    double duration{};
    std::size_t substeps{};
    std::size_t impacts{};
    double constraint_residual{};
    double contact_energy_loss{};
};


struct EvolutionResult {
    PhysicalState state;
    EvolutionDiagnostics diagnostics;
};

}

namespace mechanics {

using evolution::EvolutionDiagnostics;
using evolution::EvolutionResult;

}
