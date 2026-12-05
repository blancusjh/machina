#pragma once

#include <cstddef>

namespace mechanics::numerics::integration {

struct EvolutionOptions {
    double max_step{1.0 / 240};                      // Maximum duration of one integration substep.
    double constraint_displacement_tolerance{1e-10}; // m, gear and pin-and-slot residuals.
    double constraint_velocity_tolerance{1e-10};     // m/s, bilateral velocity residuals.
    double angular_stop_gap_tolerance{1e-10};        // rad, stop proximity and initial bounds.
    std::size_t max_substeps{100000};                // Bound on total integration work.
    std::size_t max_contact_iterations{64};    // Bound on impact events and active-set changes.
    std::size_t max_projection_iterations{32}; // Bound on nonlinear position corrections.
};

}

namespace mechanics {

using numerics::integration::EvolutionOptions;

}
