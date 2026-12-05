#pragma once

#include <optional>

#include <mechanics/physics/definitions/collision.hpp>

namespace mechanics::laws {

// The coefficient of a collision is min(e_a, e_b); an absent declaration is neutral (1).
double collision_restitution(const std::optional<definitions::CollisionProperties> &body_a,
                             const std::optional<definitions::CollisionProperties> &body_b);


// Newton restitution in the normal direction; a separating contact receives no rebound.
double separation_speed(const std::optional<definitions::CollisionProperties> &body_a,
                        const std::optional<definitions::CollisionProperties> &body_b,
                        double incoming_normal_speed);

}
