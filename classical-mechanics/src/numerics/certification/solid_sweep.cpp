#include <algorithm>
#include <cmath>
#include <numeric>

#include <mechanics/numerics/certification/solid_sweep.hpp>
#include <mechanics/physics/constraints/nonpenetration.hpp>

namespace mechanics::numerics::certification {

namespace {

struct SweepCertificate {
    std::vector<Solid> solids;
    PhysicalState state;
    bool valid{};
};


thread_local SweepCertificate certificate;


bool equal(Vec3 a, Vec3 b) {
    return a.x == b.x && a.y == b.y && a.z == b.z;
}


bool equal(Quaternion a, Quaternion b) {
    return a.w == b.w && a.x == b.x && a.y == b.y && a.z == b.z;
}


bool cached(const PhysicalModel &model, const PhysicalState &state) {
    if (!certificate.valid || model.solids().size() != certificate.solids.size() ||
        state.bodies().size() != certificate.state.bodies().size())
        return false;

    for (std::size_t i = 0; i < model.solids().size(); ++i) {
        const auto &a = model.solids()[i];
        const auto &b = certificate.solids[i];

        if (a.shape() != b.shape() || a.rotor() != b.rotor() || a.rigid_body() != b.rigid_body() ||
            a.carrier() != b.carrier() || !equal(a.centre(), b.centre()) ||
            !equal(a.orbit_offset(), b.orbit_offset()) || !equal(a.frame(), b.frame()) ||
            a.orientation() != b.orientation() || a.motion_sign() != b.motion_sign())
            return false;
    }

    for (BodyId i = 0; i < state.bodies().size(); ++i) {
        if (state.body(i).index() != certificate.state.body(i).index())
            return false;
        if (const auto *hinged = std::get_if<HingedBodyState>(&state.body(i))) {
            if (hinged->angle() != certificate.state.hinged(i).angle())
                return false;
        } else if (const auto *free = std::get_if<FreeBodyState>(&state.body(i))) {
            const auto &before = certificate.state.free(i);
            if (!equal(free->position(), before.position()) ||
                !equal(free->orientation(), before.orientation()))
                return false;
        }
    }

    return true;
}


// Bound interval refinement for one pair of material volumes.
constexpr std::size_t max_pair_intervals = 4096;
// Bound the depth of recursive interval bisection.
constexpr unsigned max_bisection_depth = 32;


Quaternion interpolate_orientation(Quaternion first, Quaternion second, double fraction) {
    double dot = first.w * second.w + first.x * second.x + first.y * second.y + first.z * second.z;

    if (dot < 0) {
        second = {-second.w, -second.x, -second.y, -second.z};
        dot = -dot;
    }
    auto relative = second * first.conjugate();
    double angle = std::atan2(
        std::sqrt(relative.x * relative.x + relative.y * relative.y + relative.z * relative.z),
        std::abs(relative.w));
    double first_weight = 1 - fraction, second_weight = fraction;

    if (angle > 0) {
        first_weight = std::sin((1 - fraction) * angle) / std::sin(angle);
        second_weight = std::sin(fraction * angle) / std::sin(angle);
    }

    return Quaternion{first_weight * first.w + second_weight * second.w,
                      first_weight * first.x + second_weight * second.x,
                      first_weight * first.y + second_weight * second.y,
                      first_weight * first.z + second_weight * second.z}
        .normalized();
}


PhysicalState midpoint(const PhysicalState &first, const PhysicalState &second) {
    auto state = first;

    for (std::size_t index = 0; index < state.bodies().size(); ++index)
        if (std::holds_alternative<HingedBodyState>(state.body(index)))
            state.hinged(index).set_angle(
                std::midpoint(first.hinged(index).angle(), second.hinged(index).angle()));

    for (std::size_t index = 0; index < state.bodies().size(); ++index) {
        if (!std::holds_alternative<FreeBodyState>(state.body(index)))
            continue;
        state.free(index).set_position(
            (first.free(index).position() + second.free(index).position()) / 2);
        state.free(index).set_orientation(interpolate_orientation(
            first.free(index).orientation(), second.free(index).orientation(), .5));
    }

    return state;
}


double motion_bound(const Solid &solid, const PhysicalState &first, const PhysicalState &second) {
    double bound = 0;

    if (solid.rotor() != 0)
        bound += solid.shape()->radial_maximum() * std::abs(second.hinged(solid.rotor()).angle() -
                                                            first.hinged(solid.rotor()).angle());

    if (solid.carrier() != 0)
        bound +=
            math::norm(solid.orbit_offset()) * std::abs(second.hinged(solid.carrier()).angle() -
                                                        first.hinged(solid.carrier()).angle());

    if (solid.rigid_body()) {
        const auto &initial_body = first.free(*solid.rigid_body());
        const auto &final_body = second.free(*solid.rigid_body());
        auto relative_orientation =
            final_body.orientation() * initial_body.orientation().conjugate();
        double angle = 2 * std::atan2(std::sqrt(relative_orientation.x * relative_orientation.x +
                                                relative_orientation.y * relative_orientation.y +
                                                relative_orientation.z * relative_orientation.z),
                                      std::abs(relative_orientation.w));
        bound += math::norm(final_body.position() - initial_body.position()) +
                 (solid.shape()->radius() + math::norm(solid.centre())) * angle;
    }

    return bound;
}


}


void verify_solid_sweep(const PhysicalModel &model, const PhysicalState &from,
                        const PhysicalState &to) {
    if (model.solids().empty())
        return;

    if (from.bodies().size() != model.bodies().size())
        throw std::invalid_argument("solid sweep state/model dimensions");
    if (!cached(model, from)) {
        for (std::size_t i = 0; i < model.solids().size(); ++i)
            for (std::size_t j = i + 1; j < model.solids().size(); ++j)
                if (!solid_pair_separated(model.solids()[i], model.solids()[j], from))
                    throw SolidIntersection("Solid intersection: " + model.solids()[i].name() +
                                            " / " + model.solids()[j].name());
        certificate = {model.solids(), from, true};
    }

    if (to.bodies().size() != model.bodies().size())
        throw std::invalid_argument("solid sweep state/model dimensions");

    bool changed = false;

    for (std::size_t index = 0; index < from.bodies().size(); ++index)
        if (std::holds_alternative<HingedBodyState>(from.body(index)))
            changed |= from.hinged(index).angle() != to.hinged(index).angle();

    for (std::size_t index = 0; index < from.bodies().size(); ++index) {
        if (!std::holds_alternative<FreeBodyState>(from.body(index)))
            continue;
        const auto &first = from.free(index);
        const auto &second = to.free(index);
        changed |= first.position().x != second.position().x ||
                   first.position().y != second.position().y ||
                   first.position().z != second.position().z ||
                   first.orientation().w != second.orientation().w ||
                   first.orientation().x != second.orientation().x ||
                   first.orientation().y != second.orientation().y ||
                   first.orientation().z != second.orientation().z;
    }

    if (!changed)
        return;

    for (std::size_t index = 0; index < model.solids().size(); ++index)
        for (std::size_t other_index = index + 1; other_index < model.solids().size();
             ++other_index) {
            const auto &first = model.solids()[index];
            const auto &second = model.solids()[other_index];

            if (solid_pair_axially_separated(first, second) ||
                solid_pair_radially_separated(first, second))
                continue;
            double travel = motion_bound(first, from, to) + motion_bound(second, from, to);

            if (travel == 0)
                continue; // static admissibility was checked separately
            std::size_t budget = 0;
            auto certify = [&](auto &&self, const PhysicalState &start, const PhysicalState &end,
                               unsigned depth) -> void {
                if (++budget > max_pair_intervals)
                    throw SolidIntersection("Swept contact could not be certified: " +
                                            first.name() + " / " + second.name());
                auto middle = midpoint(start, end);

                if (solid_pair_sweep_separated(first, second, middle, start, end))
                    return;

                if (!solid_pair_separated(first, second, middle) ||
                    !solid_pair_separated(first, second, end))
                    throw SolidIntersection("Swept solid intersection: " + first.name() + " / " +
                                            second.name());

                if (depth >= max_bisection_depth)
                    throw SolidIntersection("Unresolved swept contact: " + first.name() + " / " +
                                            second.name());
                self(self, start, middle, depth + 1);
                self(self, middle, end, depth + 1);
            };
            certify(certify, from, to, 0);
        }
    certificate = {model.solids(), to, true};
}


}
