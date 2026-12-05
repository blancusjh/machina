#pragma once

#include <mechanics/physics/definitions/force.hpp>
#include <mechanics/physics/model.hpp>

namespace mechanics::interactions {

// A numerical partial flow may select the position-dependent laws; the default
// evaluates every interaction, including viscosity.
enum class InteractionTerms { all, position_dependent };


definitions::ForceSystem interaction_forces(const PhysicalModel &model, const PhysicalState &state,
                                            InteractionTerms terms = InteractionTerms::all);
}
