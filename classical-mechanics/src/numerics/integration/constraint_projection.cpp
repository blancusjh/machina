#include <algorithm>
#include <cmath>
#include <stdexcept>

#include <mechanics/numerics/integration/constraint_projection.hpp>
#include <mechanics/numerics/linear_systems/gaussian_elimination.hpp>
#include <mechanics/physics/observables/momentum.hpp>

namespace mechanics::numerics::integration {

namespace {

// Solve positions more tightly than the externally checked admissibility bound.
constexpr double position_tolerance_fraction = .01;

}


std::vector<double> constraint_impulses(const constraints::ConstraintSystem &system,
                                        const PhysicalState &state,
                                        const std::vector<constraints::ConstraintRow> &rows,
                                        const std::vector<double> &velocity_changes) {
    math::DenseMatrix response(rows.size(), rows.size());
    const auto inverse_inertia = system.model.hinge_response(state);

    math::DenseMatrix directions(system.model.bodies().size(), rows.size());
    for (std::size_t column = 0; column < rows.size(); ++column)
        for (const auto a : system.model.hinged_body_ids())
            for (const auto b : system.model.hinged_body_ids())
                if (rows[column][b] != 0 && inverse_inertia(a, b) != 0)
                    directions(a, column) += inverse_inertia(a, b) * rows[column][b];
    for (std::size_t row = 0; row < rows.size(); ++row)
        for (std::size_t column = 0; column < rows.size(); ++column)
            for (const auto body : system.model.hinged_body_ids())
                response(row, column) += rows[row][body] * directions(body, column);

    return linear_systems::solve_linear_system(std::move(response), velocity_changes);
}


void project_momentum(const constraints::ConstraintSystem &system, PhysicalState &state,
                      EvolutionDiagnostics &diagnostics) {
    if (system.jacobian.empty())
        return;

    std::vector<double> velocity_changes;

    for (const auto &row : system.jacobian)
        velocity_changes.push_back(-system.row_velocity(row, state));

    auto multipliers = constraint_impulses(system, state, system.jacobian, velocity_changes);
    const auto before_momentum = observables::momentum(system.model, state);
    const auto before_angular_momentum = observables::angular_momentum(system.model, state);

    for (std::size_t row = 0; row < system.jacobian.size(); ++row)
        for (BodyId body : system.model.hinged_body_ids()) {
            state.hinged(body).set_angular_momentum(
                state.hinged(body).angular_momentum() +
                (system.jacobian[row][body] * multipliers[row]));
        }
    diagnostics.support_impulses.reaction.momentum +=
        before_momentum - observables::momentum(system.model, state);
    diagnostics.support_impulses.reaction.angular_momentum +=
        before_angular_momentum - observables::angular_momentum(system.model, state);
}


// SHAKE/RATTLE corrects along the initial normals. Using endpoint normals for
// the correction would introduce artificial dissipation; they enter only the Newton solve.
void project_position(constraints::ConstraintSystem &system, PhysicalState &state,
                      const std::vector<constraints::ConstraintRow> &initial_jacobian,
                      const PhysicalState &initial_state, double duration,
                      const EvolutionOptions &options, EvolutionDiagnostics &diagnostics) {
    if (initial_jacobian.empty())
        return;

    (void)diagnostics;
    const auto inverse_inertia = system.model.hinge_response(initial_state);
    math::DenseMatrix directions(system.model.bodies().size(), initial_jacobian.size());
    for (std::size_t column = 0; column < initial_jacobian.size(); ++column)
        for (const auto a : system.model.hinged_body_ids())
            for (const auto b : system.model.hinged_body_ids())
                if (initial_jacobian[column][b] != 0 && inverse_inertia(a, b) != 0)
                    directions(a, column) += inverse_inertia(a, b) * initial_jacobian[column][b];
    for (std::size_t iteration = 0; iteration < options.max_projection_iterations; ++iteration) {
        auto values = system.update(state);
        double error = 0;

        for (double value : values)
            error = std::max(error, std::abs(value));

        if (error <= options.constraint_displacement_tolerance * position_tolerance_fraction)
            return;

        math::DenseMatrix response(system.jacobian.size(), system.jacobian.size());

        for (std::size_t row = 0; row < system.jacobian.size(); ++row)
            for (std::size_t column = 0; column < system.jacobian.size(); ++column)
                for (const auto body : system.model.hinged_body_ids())
                    response(row, column) += system.jacobian[row][body] * directions(body, column);

        for (double &value : values)
            value = -value;

        auto multipliers = linear_systems::solve_linear_system(std::move(response), values);

        for (std::size_t row = 0; row < system.jacobian.size(); ++row)
            for (BodyId body : system.model.hinged_body_ids()) {
                const double angular_impulse =
                    initial_jacobian[row][body] * multipliers[row] / duration;
                const double displacement = directions(body, row) * multipliers[row];
                state.hinged(body).set_angle(state.hinged(body).angle() + displacement);
                state.hinged(body).set_angular_momentum(state.hinged(body).angular_momentum() +
                                                        (angular_impulse));
            }
    }

    throw std::runtime_error("nonlinear position projection did not converge");
}
}
