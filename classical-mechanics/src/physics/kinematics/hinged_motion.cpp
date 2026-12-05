#include <cmath>
#include <utility>

#include <mechanics/physics/kinematics/rigid_motion.hpp>
#include <mechanics/physics/model.hpp>

namespace mechanics {

namespace {

constexpr double parallel_hinge_axis_sine_tolerance = 1e-12;

}


std::vector<std::pair<BodyId, Vec3>>
PhysicalModel::centre_velocity_jacobian(const PhysicalState &state, BodyId body) const {
    const auto orientation = configuration(state, body).orientation();
    const auto axis = orientation.rotate({0, 0, 1});
    const auto offset =
        orientation.rotate(this->body(body).centre_of_mass() - this->body(body).reference_point());
    std::vector<std::pair<BodyId, Vec3>> jacobian{{body, math::cross(axis, offset)}};
    for (auto attachment = hinge(body); attachment->support() != frame();
         attachment = hinge(attachment->support())) {
        const auto support = attachment->support();
        if (!hinge(support))
            throw std::invalid_argument(
                "the reduced hinge flow requires a resting or hinged support");
        const auto support_orientation = configuration(state, support).orientation();
        const auto support_axis = support_orientation.rotate({0, 0, 1});
        const auto link =
            support_orientation.rotate(attachment->point() - this->body(support).reference_point());
        jacobian.emplace_back(support, math::cross(support_axis, link));
    }
    return jacobian;
}


definitions::Configuration PhysicalModel::configuration(const PhysicalState &state,
                                                        BodyId body) const {
    if (std::holds_alternative<RestingBodyState>(state.body(body)))
        return {this->body(body).reference_point(), {}};
    if (const auto *free = std::get_if<FreeBodyState>(&state.body(body)))
        return free->configuration();
    const auto &attachment = *hinge(body);
    const auto support = configuration(state, attachment.support());
    const auto world_axis = support.orientation().rotate(attachment.axis());
    if (attachment.support() != frame() &&
        math::norm(math::cross(world_axis, support.orientation().rotate({0, 0, 1}))) >
            parallel_hinge_axis_sine_tolerance)
        throw std::invalid_argument(
            "absolute-angle hinge coordinates require parallel carrier axes");
    const auto position =
        support.position() +
        support.orientation().rotate(attachment.point() -
                                     this->body(attachment.support()).reference_point());
    const auto orientation = Quaternion::from_z_axis(world_axis) *
                             Quaternion::axis_angle({0, 0, 1}, state.hinged(body).angle());
    return {position, orientation.normalized()};
}


std::vector<definitions::QuantityOfMotion>
PhysicalModel::quantities_of_motion(const PhysicalState &state) const {
    const auto velocities = angular_velocities(state);
    std::vector<definitions::QuantityOfMotion> motions(bodies_.size());
    for (BodyId body = 1; body < bodies_.size(); ++body) {
        if (const auto *free = std::get_if<FreeBodyState>(&state.body(body))) {
            motions[body] = free->motion();
            continue;
        }
        Vec3 centre_velocity;
        for (const auto &[coordinate, derivative] : centre_velocity_jacobian(state, body))
            centre_velocity += velocities[coordinate] * derivative;
        const auto orientation = configuration(state, body).orientation();
        const Vec3 material_rotation{0, 0, velocities[body]};
        motions[body] = {
            this->body(body).mass() * centre_velocity,
            orientation.rotate(this->body(body).mass_distribution().inertia() * material_rotation)};
    }
    return motions;
}


definitions::QuantityOfMotion PhysicalModel::quantity_of_motion(const PhysicalState &state,
                                                                BodyId body) const {
    return quantities_of_motion(state).at(body);
}


math::DenseMatrix PhysicalModel::hinge_mass_matrix(const PhysicalState &state) const {
    math::DenseMatrix form(bodies_.size(), bodies_.size());
    for (BodyId body : hinged_body_ids()) {
        form(body, body) += hinge_inertia(body);
        const auto jacobian = centre_velocity_jacobian(state, body);
        for (const auto &[a, velocity_a] : jacobian)
            for (const auto &[b, velocity_b] : jacobian)
                if (a != b)
                    form(a, b) += this->body(body).mass() * math::dot(velocity_a, velocity_b);
    }
    return form;
}


math::DenseMatrix PhysicalModel::hinge_response(const PhysicalState &state) const {
    const auto ids = hinged_body_ids();
    const auto form = hinge_mass_matrix(state);
    math::DenseMatrix moving(ids.size(), ids.size());
    for (std::size_t a = 0; a < ids.size(); ++a)
        for (std::size_t b = 0; b < ids.size(); ++b)
            moving(a, b) = form(ids[a], ids[b]);
    const auto inverse = math::inverse_quadratic_form(moving);
    math::DenseMatrix response(bodies_.size(), bodies_.size());
    for (std::size_t a = 0; a < ids.size(); ++a)
        for (std::size_t b = 0; b < ids.size(); ++b)
            response(ids[a], ids[b]) = inverse(a, b);
    return response;
}


std::vector<double> PhysicalModel::angular_velocities(const PhysicalState &state) const {
    const auto form = hinge_mass_matrix(state);
    const auto ids = hinged_body_ids();
    bool diagonal = true;
    for (const auto a : ids)
        for (const auto b : ids)
            diagonal = diagonal && (a == b || form(a, b) == 0);
    std::vector<double> velocities(bodies_.size());
    if (diagonal) {
        for (const auto body : ids)
            velocities[body] = state.hinged(body).angular_momentum() / form(body, body);
        return velocities;
    }
    const auto response = hinge_response(state);
    for (const auto a : ids)
        for (const auto b : ids)
            velocities[a] += response(a, b) * state.hinged(b).angular_momentum();
    return velocities;
}


std::vector<double>
PhysicalModel::angular_momenta(const PhysicalState &state,
                               const std::vector<double> &angular_velocities) const {
    if (angular_velocities.size() != bodies_.size())
        throw std::invalid_argument("hinge velocities must be indexed by body");
    const auto form = hinge_mass_matrix(state);
    std::vector<double> momenta(bodies_.size());
    for (const auto a : hinged_body_ids())
        for (const auto b : hinged_body_ids())
            momenta[a] += form(a, b) * angular_velocities[b];
    return momenta;
}


void PhysicalModel::establish_hinge_inertias() {
    std::fill(orbital_inertias_.begin(), orbital_inertias_.end(), 0);
    for (const auto &attachment : hinges_) {
        for (auto carried = &attachment; carried->support() != frame();
             carried = hinge(carried->support())) {
            const auto support = carried->support();
            if (!hinge(support))
                break;
            const auto offset = carried->point() - body(support).reference_point();
            orbital_inertias_[support] +=
                body(attachment.body()).mass() * (offset.x * offset.x + offset.y * offset.y);
        }
    }
}


bool PhysicalModel::constant_hinge_mass_matrix() const {
    for (const auto id : hinged_body_ids())
        if (hinge(id)->support() != frame()) {
            const auto offset = body(id).centre_of_mass() - body(id).reference_point();
            if (offset.x != 0 || offset.y != 0)
                return false;
        }
    return true;
}

}
