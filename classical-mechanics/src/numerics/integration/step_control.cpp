#include <algorithm>
#include <cmath>
#include <stdexcept>

#include <mechanics/numerics/certification/solid_sweep.hpp>
#include <mechanics/numerics/integration/step_control.hpp>
#include <mechanics/physics/constraints/nonpenetration.hpp>
#include <mechanics/physics/kinematics/rigid_motion.hpp>
#include <mechanics/physics/observables/momentum.hpp>

namespace mechanics::numerics::integration {

namespace {

// Initial angular-rate bound for solid sweep certification.
constexpr double max_rotation_per_substep = .08;
// Initial relative-angle bound for the eccentric coupling.
constexpr double max_eccentric_rotation_per_substep = .15;

}


SubstepPlan plan_substeps(const PhysicalModel &model, const PhysicalState &initial, double duration,
                          const EvolutionOptions &options) {
    double max_step = options.max_step;

    if (!model.solids().empty()) {
        for (BodyId body : model.free_body_ids()) {
            double rate = math::norm(
                kinematics::RigidMotion{model.body(body), initial.free(body)}.angular_velocity());

            if (rate > 0)
                max_step = std::min(max_step, max_rotation_per_substep / rate);
        }

        for (BodyId body : model.hinged_body_ids()) {
            double rate = std::abs(model.angular_velocities(initial)[body]);

            if (rate > 0)
                max_step = std::min(max_step, max_rotation_per_substep / rate);
        }
    }

    for (const auto &coupling : model.pin_and_slots()) {
        double rate = model.angular_velocities(initial)[coupling.pin()];

        if (coupling.carrier() != 0)
            rate -= model.angular_velocities(initial)[coupling.carrier()];

        if (std::abs(rate) > 0)
            max_step = std::min(max_step, max_eccentric_rotation_per_substep / std::abs(rate));
    }
    const double count = std::ceil(duration / max_step);

    if (!std::isfinite(count) || count > static_cast<double>(options.max_substeps))
        throw std::runtime_error("substep budget exhausted");
    auto count_integer = static_cast<std::size_t>(std::max(1.0, count));
    double substep_duration = duration / static_cast<double>(count_integer);
    return {count_integer, substep_duration};
}


EvolutionResult integrate(const PhysicalModel &model, const PhysicalState &initial, double duration,
                          const definitions::ForceSystem &external,
                          constraints::ConstraintSystem &constraint_system, IntegrationStep step,
                          const EvolutionOptions &options) {
    const auto plan = plan_substeps(model, initial, duration, options);
    EvolutionResult result{initial, {}};
    auto &state = result.state;

    for (std::size_t index = 0; index < plan.count; ++index) {
        step(model, state, external, plan.duration, constraint_system, options, result.diagnostics);
        state.set_time(initial.time() + static_cast<double>(index + 1) * plan.duration);
        numerics::certification::verify_solid_sweep(model, state, state);
        result.diagnostics.constraint_residual =
            std::max(result.diagnostics.constraint_residual, constraint_system.residual(state));

        if (result.diagnostics.constraint_residual > options.constraint_displacement_tolerance)
            throw std::runtime_error("constraint projection failed");
    }
    state.set_time(initial.time() + duration);

    if (!std::isfinite(state.time()))
        throw std::runtime_error("time overflow");

    result.diagnostics.duration = duration;
    result.diagnostics.substeps = plan.count;
    return result;
}
}
