#include <algorithm>

#include <mechanics/physics/laws/collision.hpp>

namespace mechanics::laws {

double collision_restitution(const std::optional<definitions::CollisionProperties> &body_a,
                             const std::optional<definitions::CollisionProperties> &body_b) {
    return std::min(body_a ? body_a->restitution() : 1., body_b ? body_b->restitution() : 1.);
}


double separation_speed(const std::optional<definitions::CollisionProperties> &body_a,
                        const std::optional<definitions::CollisionProperties> &body_b,
                        double incoming_normal_speed) {
    return std::max(0., -collision_restitution(body_a, body_b) * incoming_normal_speed);
}
}
