#pragma once
#include <mechanics/physics/model.hpp>

namespace mechanics {

struct SymplecticEuler {};
struct VelocityVerlet {};
struct EvolutionOptions {
    double max_step{1.0/240};
    double constraint_tolerance{1e-10};
    std::size_t max_substeps{100000};
    std::size_t max_contact_iterations{64};
    std::size_t max_projection_iterations{32};
};
struct EvolutionDiagnostics {
    std::size_t substeps{};
    std::size_t impacts{};
    double constraint_residual{};
    double contact_energy_loss{};
    // Net impulses of the ideal meshes over this evolution interval, N s.
    // Positive sign follows the mesh's rolling coordinate.
    std::vector<double> gear_impulses;
};
struct EvolutionResult {
    PhysicalState state;
    EvolutionDiagnostics diagnostics;
};

// T_hat(dt): all-or-nothing, input state unchanged, returns at t+dt.
// Inputs are constant over this interval; time-varying controllers call again
// at their sampling times. Exceptions report invalid data or nonconvergence.
EvolutionResult evolve_step(const PhysicalModel&,const PhysicalState&,double dt,
    const PhysicalInputs& = {},VelocityVerlet = {},const EvolutionOptions& = {});
EvolutionResult evolve_step(const PhysicalModel&,const PhysicalState&,double dt,
    const PhysicalInputs&,SymplecticEuler,const EvolutionOptions& = {});

} // namespace mechanics
