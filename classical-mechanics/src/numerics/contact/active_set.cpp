#include <mechanics/numerics/contact/active_set.hpp>
#include <mechanics/numerics/integration/constraint_projection.hpp>
#include <mechanics/physics/kinematics/rigid_motion.hpp>
#include <mechanics/physics/laws/collision.hpp>
#include <mechanics/physics/observables/energy.hpp>
#include <mechanics/physics/observables/momentum.hpp>

namespace mechanics::numerics::contact {

using constraints::ConstraintRow;
using constraints::ConstraintSystem;
using integration::constraint_impulses;

namespace {

// Angular-stop normal velocity and normal impulse have different dimensions.
constexpr double angular_stop_velocity_tolerance = 1e-12; // rad/s
constexpr double angular_stop_impulse_tolerance = 1e-12;  // kg m^2/s

struct Contact {
    ConstraintRow row;
    double target{};
};

}


void resolve_impacts(const PhysicalModel &model, PhysicalState &state,
                     const ConstraintSystem &constraint_system, const EvolutionOptions &options,
                     EvolutionDiagnostics &diagnostics) {
    std::vector<Contact> contacts;

    for (const auto &stop : model.angular_stops()) {
        const auto &body_state = state.hinged(stop.body());
        double angular_velocity = model.angular_velocities(state)[stop.body()];

        for (int side : {1, -1}) {
            double gap = constraints::normal_gap(stop, body_state.angle(), side);

            if (gap > options.angular_stop_gap_tolerance)
                continue;
            auto row = constraints::normal_jacobian(stop, model.bodies().size(), side);
            double normal_speed = side * angular_velocity;
            contacts.push_back(
                {std::move(row),
                 laws::separation_speed(model.body(stop.body()).collision_properties(),
                                        model.body(stop.reference()).collision_properties(),
                                        normal_speed)});
        }
    }

    if (contacts.empty())
        return;
    const PhysicalState before = state;
    std::vector<bool> active(contacts.size());

    for (std::size_t contact_index = 0; contact_index < contacts.size(); ++contact_index)
        active[contact_index] =
            constraint_system.row_velocity(contacts[contact_index].row, before) <
            -angular_stop_velocity_tolerance;

    for (std::size_t iteration = 0; iteration < options.max_contact_iterations; ++iteration) {
        std::vector<ConstraintRow> rows = constraint_system.jacobian;
        std::vector<double> velocity_changes;

        for (const auto &row : constraint_system.jacobian)
            velocity_changes.push_back(-constraint_system.row_velocity(row, before));
        std::vector<std::size_t> indices;

        for (std::size_t contact_index = 0; contact_index < contacts.size(); ++contact_index)
            if (active[contact_index]) {
                rows.push_back(contacts[contact_index].row);
                velocity_changes.push_back(
                    contacts[contact_index].target -
                    constraint_system.row_velocity(contacts[contact_index].row, before));
                indices.push_back(contact_index);
            }
        auto multipliers = constraint_impulses(constraint_system, before, rows, velocity_changes);
        state = before;

        for (std::size_t contact_index = 0; contact_index < rows.size(); ++contact_index)
            for (BodyId index : model.hinged_body_ids())
                state.hinged(index).set_angular_momentum(state.hinged(index).angular_momentum() +
                                                         rows[contact_index][index] *
                                                             multipliers[contact_index]);
        bool changed = false;

        for (std::size_t index = 0; index < indices.size(); ++index)
            if (multipliers[constraint_system.jacobian.size() + index] <
                -angular_stop_impulse_tolerance) {
                active[indices[index]] = false;
                changed = true;
                break;
            }

        if (changed)
            continue;

        for (std::size_t contact_index = 0; contact_index < contacts.size(); ++contact_index)
            if (!active[contact_index] &&
                constraint_system.row_velocity(contacts[contact_index].row, state) <
                    contacts[contact_index].target - angular_stop_velocity_tolerance) {
                active[contact_index] = true;
                changed = true;
                break;
            }

        if (changed)
            continue;
        diagnostics.support_impulses.reaction.momentum +=
            observables::momentum(model, before) - observables::momentum(model, state);
        diagnostics.support_impulses.reaction.angular_momentum +=
            observables::angular_momentum(model, before) -
            observables::angular_momentum(model, state);

        diagnostics.impacts += indices.size();
        diagnostics.contact_energy_loss +=
            kinetic_energy(model, before) - kinetic_energy(model, state);

        return;
    }
    throw std::runtime_error("contact active set did not converge");
}

}
