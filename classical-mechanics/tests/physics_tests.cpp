#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <stdexcept>

#include <mechanics/gears/gears.hpp>
#include <mechanics/physics/constraints/system.hpp>
#include <mechanics/physics/definitions/force.hpp>
#include <mechanics/physics/definitions/motion.hpp>
#include <mechanics/physics/evolution/flow.hpp>
#include <mechanics/physics/evolution/partial_flows.hpp>
#include <mechanics/physics/interactions/interaction_forces.hpp>
#include <mechanics/physics/kinematics/rigid_motion.hpp>
#include <mechanics/physics/laws/motion.hpp>
#include <mechanics/physics/observables/energy.hpp>
#include <mechanics/physics/observables/momentum.hpp>
#include <mechanics/physics/observables/support_reactions.hpp>

#ifdef MECHANICS_ANTIKYTHERA
#include <antikythera/antikythera.hpp>
#include <antikythera/astronomy.hpp>
#endif

using namespace mechanics;


namespace {

constexpr double benchmark_bronze_density = 8700; // kg/m^3


RigidBody fixture_frame() {
    return {"frame", definitions::ContinuousMatter{*math::solid_box({1, 1, 1}), 1}};
}


void near(double a, double b, double tolerance, const char *label) {
    if (!std::isfinite(a) || std::abs(a - b) > tolerance)
        throw std::runtime_error(std::string(label) + ": " + std::to_string(a) + " vs " +
                                 std::to_string(b));
}


void check(bool b, const char *label) {
    if (!b)
        throw std::runtime_error(label);
}


template <class F> void rejects(F f) {
    bool threw = false;
    try {
        f();
    } catch (const std::exception &) {
        threw = true;
    }
    check(threw, "expected explicit failure");
}


PhysicalModel rotor() {
    PhysicalModel model{fixture_frame()};
    for (auto body : std::vector<RigidBody>{{"rotor", 1, {1, 1, 1}}})
        model.add_body(std::move(body));
    for (BodyId id = 1; id < model.bodies().size(); ++id)
        model.add_hinge({id, model.frame(), {}, {0, 0, 1}});

    return model;
}


PhysicalState make_rotor_state(double angle = 0, double momentum = 0) {
    PhysicalState state;
    state = PhysicalState{{RestingBodyState{}, HingedBodyState{angle, momentum}}, state.time()};

    return state;
}


double oscillator_error(double duration) {
    auto model = rotor();
    model.set_springs({{1, model.frame(), 4, 0}});
    EvolutionOptions options;
    options.max_step = duration;
    auto state = evolve(model, make_rotor_state(1), 1, {}, VelocityVerlet{}, options).state;

    return std::hypot(state.hinged(1).angle() - std::cos(2),
                      state.hinged(1).angular_momentum() + 2 * std::sin(2));
}


}


int main() {
    int failures = 0;
    auto test = [&](const char *name, std::function<void()> f) {
        try {
            f();
            std::cout << "PASS " << name << '\n';
        } catch (const std::exception &e) {
            ++failures;
            std::cerr << "FAIL " << name << ": " << e.what() << '\n';
        }
    };
    test("constraint tolerances bound distinct physical dimensions", [] {
        PhysicalModel model{fixture_frame()};
        model.add_body(RigidBody{"a", 1, {1, 1, 1}});
        model.add_body(RigidBody{"b", 1, {1, 1, 1}});
        model.add_hinge({1, 0, {}, {0, 0, 1}});
        model.add_hinge({2, 0, {}, {0, 0, 1}});
        model.set_gear_meshes({{1, 2, 0, .02, .03, 0}});
        PhysicalState state{{RestingBodyState{}, HingedBodyState{}, HingedBodyState{}}};
        const auto rejected = [&](const PhysicalModel &system, const PhysicalState &configuration,
                                  const EvolutionOptions &options) {
            try {
                evolve(system, configuration, 0, {}, VelocityVerlet{}, options);
            } catch (const std::invalid_argument &) {
                return true;
            }
            return false;
        };
        EvolutionOptions options;
        options.constraint_displacement_tolerance = 1e-7;
        options.constraint_velocity_tolerance = 1e-12;
        state.hinged(1).set_angle(2.5e-6); // 5e-8 m rolling residual
        check(!rejected(model, state, options), "metre residual accepted within its bound");
        options.constraint_displacement_tolerance = 1e-9;
        options.constraint_velocity_tolerance = 1;
        check(rejected(model, state, options), "velocity bound cannot relax displacement");

        state.hinged(1).set_angle(0);
        state.hinged(1).set_angular_momentum(1e-6); // 2e-8 m/s rolling residual
        options.constraint_displacement_tolerance = 1e-12;
        options.constraint_velocity_tolerance = 1e-7;
        check(!rejected(model, state, options), "velocity residual accepted within its bound");
        options.constraint_displacement_tolerance = 1;
        options.constraint_velocity_tolerance = 1e-9;
        check(rejected(model, state, options), "displacement bound cannot relax velocity");

        model.set_gear_meshes({});
        model.set_angular_stops({{1, -1, 1, 0}});
        state.hinged(1) = {1 + 5e-8, 0};
        options.angular_stop_gap_tolerance = 1e-7;
        check(!rejected(model, state, options), "radian gap accepted within its bound");
        options.angular_stop_gap_tolerance = 1e-9;
        check(rejected(model, state, options), "metre bounds cannot relax a radian bound");
    });

    test("general gear and pin-and-slot constructions", [] {
        Gear gear_a{"a", 1, 24, .002, .004, 8700, {}};
        Gear gear_b{"b", 2, 48, .002, .004, 8700, {}};
        const auto mesh = gears::gear_mesh(gear_a, gear_b, 0, .2, -.1);
        near(mesh.first_radius(), .024, 1e-16, "pitch radius a");
        near(mesh.second_radius(), .048, 1e-16, "pitch radius b");
        near(mesh.rolling_constant(), 0, 1e-16, "initial rolling compatibility");
        const ArborMount pin{1, {}, 3, {}}, slot{2, {}, 3, {0, .002, 0}};
        const auto coupling = gears::pin_and_slot(pin, slot, .01);
        near(coupling.centre_distance(), .002, 1e-16, "arbor eccentricity");
        near(coupling.offset_direction(), std::acos(-1) / 2, 1e-16, "arbor offset direction");
        check(coupling.carrier() == 3, "common carrier retained");
    });

    test("constant torque analytic solution and state immutability", [] {
        auto model = rotor();
        auto state = make_rotor_state(.2, .4);
        auto result = evolve(model, state, 2, {{}, {{1, {0, 0, .3}, {}}}});
        near(result.state.hinged(1).angle(), .2 + .4 * 2 + .5 * .3 * 4, 1e-12, "angle");
        near(result.state.hinged(1).angular_momentum(), 1, 1e-12, "momentum");
        near(result.state.time(), 2, 0, "time");
        near(state.hinged(1).angle(), .2, 0, "input unchanged");
    });

    test("ballistic rigid body and gravitational energy", [] {
        PhysicalModel model{fixture_frame()};
        for (auto body : std::vector<RigidBody>{{"body", 2, {1, 1, 1}}})
            model.add_body(std::move(body));
        model.set_gravity(UniformGravity{{0, -9.81, 0}});
        PhysicalState state;
        state = PhysicalState{{RestingBodyState{}, FreeBodyState{{0, 10, 0}, {}, {2, 0, 0}, {}}},
                              state.time()};
        auto result = evolve(model, state, 1).state;
        near(result.free(1).position().x, 1, 1e-12, "x");
        near(result.free(1).position().y, 10 - 9.81 / 2, 1e-11, "y");
        near(total_energy(model, result), total_energy(model, state), 1e-10, "energy");
    });

    test("rigid point kinematics agrees with a moving rotated configuration", [] {
        const RigidBody body{"body", 2, {1, 2, 3}};
        FreeBodyState state{
            {1, -2, 3}, Quaternion::axis_angle({0, 0, 1}, .7), {2, 4, -2}, {0, 0, 6}};
        const Vec3 local{.3, -.2, .1};
        const double interval = 1e-6;
        auto before = state, after = state;
        before.set_position(state.position() -
                            interval * mechanics::kinematics::RigidMotion{body, state}.velocity());
        after.set_position(state.position() +
                           interval * mechanics::kinematics::RigidMotion{body, state}.velocity());
        before.set_orientation(Quaternion::axis_angle({0, 0, 1}, -2 * interval) *
                               state.orientation());
        after.set_orientation(Quaternion::axis_angle({0, 0, 1}, 2 * interval) *
                              state.orientation());
        const auto derivative =
            (mechanics::kinematics::RigidPlacement{body, after.configuration()}.point_position(
                 local) -
             mechanics::kinematics::RigidPlacement{body, before.configuration()}.point_position(
                 local)) /
            (2 * interval);
        near(math::norm(derivative -
                        mechanics::kinematics::RigidMotion{body, state}.point_velocity(local)),
             0, 1e-9, "material point velocity is the derivative of its position");
    });

    test("anisotropic free rigid body momentum and rotation", [] {
        PhysicalModel model{fixture_frame()};
        for (auto body : std::vector<RigidBody>{{"top", 1, {2, 3, 4}}})
            model.add_body(std::move(body));
        PhysicalState state;
        state =
            PhysicalState{{RestingBodyState{}, FreeBodyState{{}, {}, {}, {1, 2, 3}}}, state.time()};
        auto result = evolve(model, state, 10).state;
        near(math::norm(result.free(1).angular_momentum() - state.free(1).angular_momentum()), 0, 0,
             "angular momentum");
        near(result.free(1).orientation().squared_norm(), 1, 1e-12, "unit orientation");
        near(total_energy(model, result), total_energy(model, state), 1e-5,
             "bounded rotational energy error");
        check(std::abs(result.free(1).orientation().w - 1) > .01, "rotation evolved");
    });

    test("particle-derived rigid body matches the aggregate trajectory", [] {
        std::vector<definitions::Particle> sample;
        const Vec3 material_centre{.2, -.3, .4};

        for (double x : {-.5, .5})
            for (double y : {-.5, .5})
                for (double z : {-.5, .5})
                    sample.push_back({.25, material_centre + Vec3{x, y, z}});
        const definitions::DiscreteMatter particles{std::move(sample)};
        const auto distribution = particles.mass_distribution();
        const auto principal_axes = math::eigensystem(distribution.inertia());
        PhysicalModel model{fixture_frame()};
        for (auto body : std::vector<RigidBody>{
                 {"particle aggregate", distribution.mass(), principal_axes.values}})
            model.add_body(std::move(body));
        model.set_gravity(UniformGravity{{0, -9.81, 0}});
        const Vec3 initial_position{1, 3, -.4}, initial_velocity{.3, .2, -.1};
        const double spin = 2;
        const auto initial_orientation = Quaternion::axis_angle({0, 0, 1}, .4);
        PhysicalState state;
        state = PhysicalState{
            {RestingBodyState{}, FreeBodyState{initial_position,
                                               initial_orientation,
                                               distribution.mass() * initial_velocity,
                                               {0, 0, distribution.inertia()(2, 2) * spin}}},
            state.time()};

        for (int sample = 1; sample <= 50; ++sample) {
            state = evolve(model, state, .02).state;
            const auto &body = state.free(1);
            const double time = state.time();
            const auto centre = initial_position + time * initial_velocity +
                                (.5 * time * time) * model.gravity().acceleration();
            const auto orientation =
                Quaternion::axis_angle({0, 0, 1}, spin * time) * initial_orientation;
            Vec3 aggregate_momentum, aggregate_angular_momentum;

            for (const auto &particle : particles.particles()) {
                const auto offset =
                    orientation.rotate(particle.position() - distribution.centre_of_mass());
                const auto position = centre + offset;
                const auto particle_velocity = initial_velocity +
                                               time * model.gravity().acceleration() +
                                               math::cross({0, 0, spin}, offset);
                const definitions::Particle world_particle{particle.mass(), position};
                aggregate_momentum += world_particle.momentum(particle_velocity);
                aggregate_angular_momentum +=
                    world_particle.angular_momentum(particle_velocity, centre);
                near(math::norm(body.configuration().point_position(particle.position() -
                                                                    distribution.centre_of_mass()) -
                                position),
                     0, 2e-12, "each constrained particle follows the rigid-body trajectory");
            }
            near(math::norm(body.momentum() - aggregate_momentum), 0, 2e-12,
                 "evolved rigid momentum matches the particle aggregate");
            near(math::norm(body.angular_momentum() - aggregate_angular_momentum), 0, 2e-12,
                 "evolved angular momentum matches the particle aggregate");
        }
    });

    test("Verlet second order convergence", [] {
        check(oscillator_error(.02) / oscillator_error(.01) > 3.8, "second order error ratio");
    });

    test("long oscillator run bounded energy", [] {
        auto model = rotor();
        model.set_springs({{1, model.frame(), 4, 0}});
        auto state = make_rotor_state(1);
        double E = total_energy(model, state), error = 0;

        for (int i = 0; i < 2000; ++i) {
            state = evolve(model, state, .05).state;
            error = std::max(error, std::abs(total_energy(model, state) - E));
        }
        check(error < 4e-5, "oscillator energy bound");
    });

    test("symplectic Euler oscillator bounded energy", [] {
        auto model = rotor();
        model.set_springs({{1, model.frame(), 4, 0}});
        auto state = make_rotor_state(1);
        double error = 0;

        for (int i = 0; i < 2000; ++i) {
            state = evolve(model, state, .05, {}, SymplecticEuler{}).state;
            error = std::max(error, std::abs(total_energy(model, state) - 2));
        }
        check(error < .02, "symplectic Euler energy bound");
    });

    test("a moving off-centre reference preserves the particle trajectory", [] {
        std::vector<definitions::Particle> particles;
        const Vec3 centre{.2, -.3, .4};
        for (double x : {-.5, .5})
            for (double y : {-.5, .5})
                for (double z : {-.5, .5})
                    particles.emplace_back(.25, centre + Vec3{x, y, z});
        const definitions::Matter matter{particles};
        PhysicalModel centred{fixture_frame()}, offset{fixture_frame()};
        centred.add_body(RigidBody{"aggregate", matter});
        offset.add_body(RigidBody{"aggregate", matter, Vec3{.6, -.1, -.2}});
        centred.set_gravity(UniformGravity{{0, -9.81, 0}});
        offset.set_gravity(UniformGravity{{0, -9.81, 0}});
        const Vec3 initial_centre{1, 3, -.4};
        const auto orientation = Quaternion::axis_angle({0, 0, 1}, .4);
        const definitions::QuantityOfMotion motion{{.6, .4, -.2}, {0, 0, 2}};
        PhysicalState a{{RestingBodyState{}, FreeBodyState{{initial_centre, orientation}, motion}}};
        const auto reference_offset =
            offset.body(1).centre_of_mass() - offset.body(1).reference_point();
        PhysicalState b{
            {RestingBodyState{},
             FreeBodyState{{initial_centre - orientation.rotate(reference_offset), orientation},
                           motion}}};
        for (int step = 0; step < 50; ++step) {
            a = evolve(centred, a, .02).state;
            b = evolve(offset, b, .02).state;
            near(math::norm(a.free(1).momentum() - b.free(1).momentum()), 0, 2e-12,
                 "reference-independent momentum");
            near(math::norm(a.free(1).angular_momentum() - b.free(1).angular_momentum()), 0, 2e-12,
                 "gravity exerts no torque about the centre of mass");
            near(math::norm(angular_momentum(centred, a) - angular_momentum(offset, b)), 0, 2e-12,
                 "world angular momentum is independent of the configured reference");
            for (const auto &particle : particles) {
                const auto position_a =
                    mechanics::kinematics::RigidPlacement{centred.body(1),
                                                          a.free(1).configuration()}
                        .point_position(particle.position());
                const auto position_b =
                    mechanics::kinematics::RigidPlacement{offset.body(1), b.free(1).configuration()}
                        .point_position(particle.position());
                near(math::norm(position_a - position_b), 0, 2e-12,
                     "every particle follows the same trajectory with either reference");
                const auto velocity_a =
                    mechanics::kinematics::RigidMotion{centred.body(1), a.free(1).configuration(),
                                                       a.free(1).motion()}
                        .point_velocity(particle.position());
                const auto velocity_b =
                    mechanics::kinematics::RigidMotion{offset.body(1), b.free(1).configuration(),
                                                       b.free(1).motion()}
                        .point_velocity(particle.position());
                near(math::norm(velocity_a - velocity_b), 0, 2e-12,
                     "translation-rotation coupling preserves each particle velocity");
            }
        }
    });

    test("gear train analytic ratio and reflected inertia", [] {
        auto train = demonstration_train(benchmark_bronze_density);
        auto state = train.initial_state;
        double I = train.model.hinge_inertia(1) + .25 * train.model.hinge_inertia(2) +
                   train.model.hinge_inertia(3) / 36;
        double torque = .0002, duration = 2;
        auto result =
            evolve(train.model, state, duration, {{}, {{train.drive, {0, 0, torque}, {}}}});
        const auto &b = result.state;
        near(b.hinged(1).angle(), 2 * duration + .5 * torque / I * duration * duration, 1e-10,
             "reflected inertia");
        near(b.hinged(2).angle(), -b.hinged(1).angle() / 2, 1e-12, "first ratio");
        near(b.hinged(3).angle(), b.hinged(1).angle() / 6, 1e-12, "second ratio");
        near(result.diagnostics.constraint_residual, 0, 1e-12, "constraint residual");
    });

    test("ideal gears conserve energy without input", [] {
        auto train = demonstration_train(benchmark_bronze_density);
        auto state = evolve(train.model, train.initial_state, 20).state;
        near(total_energy(train.model, state), total_energy(train.model, train.initial_state),
             1e-14, "gear energy");
    });

    test("carrier gearing conserves total angular momentum", [] {
        PhysicalModel model{fixture_frame()};
        for (auto body : std::vector<RigidBody>{
                 {"sun", 1, {1, 1, 1}}, {"planet", 1, {2, 2, 2}}, {"carrier", 1, {3, 3, 3}}})
            model.add_body(std::move(body));
        for (BodyId id = 1; id < model.bodies().size(); ++id)
            model.add_hinge({id, model.frame(), {}, {0, 0, 1}});
        model.set_gear_meshes({{1, 2, 3, 1, 2, 0}});
        PhysicalState state;
        state = PhysicalState{{RestingBodyState{}, HingedBodyState{0, 1}, HingedBodyState{0, 1},
                               HingedBodyState{0, 2}},
                              state.time()};
        auto result = evolve(model, state, 1).state;
        double L = 0;

        for (BodyId body : model.hinged_body_ids())
            L += result.hinged(body).angular_momentum();
        near(L, 4, 1e-12, "total momentum");
    });

    test("viscous bearing exact flow retains coupled inertia at zero companion momentum", [] {
        PhysicalModel model{fixture_frame()};
        model.add_body(RigidBody{"carrier", 1, {2, 2, 2}});
        const definitions::DiscreteMatter matter{
            std::vector<definitions::Particle>{{1, {1.5, 0, 0}},
                                               {1, {.5, 0, 0}},
                                               {1, {1, .5, 0}},
                                               {1, {1, -.5, 0}},
                                               {1, {1, 0, .5}},
                                               {1, {1, 0, -.5}}}};
        model.add_body(RigidBody{"eccentric matter", matter, Vec3{}});
        model.add_hinge({1, 0, {}, {0, 0, 1}});
        model.add_hinge({2, 1, {1, 0, 0}, {0, 0, 1}});
        model.set_bearings({{2, 2, 0}});
        // Six unit particles give I_CM=1, I_hinge=7 and orbital inertia=6.
        // M=[[8,6],[6,7]], so M^-1=[[.35,-.3],[-.3,.4]].
        for (double carrier_momentum : {0., 1.5}) {
            PhysicalState state{
                {RestingBodyState{}, HingedBodyState{0, carrier_momentum}, HingedBodyState{0, 3}}};
            const double energy = kinetic_energy(model, state);
            const double equilibrium = .3 * carrier_momentum / .4;
            const double expected = equilibrium + (3 - equilibrium) * std::exp(-2 * .4 * .7);
            const auto support = evolution::viscous_dissipation(model, state, .7);
            near(state.hinged(2).angular_momentum(), expected, 2e-15,
                 "coupled exponential bearing flow");
            near(state.hinged(1).angular_momentum(), carrier_momentum, 0,
                 "companion conjugate momentum unchanged in this partial flow");
            near(support.z, 3 - expected, 2e-15, "bearing action and support balance");
            check(kinetic_energy(model, state) < energy, "viscosity dissipates coupled energy");
        }
    });

    test("viscous bearing exact free decay", [] {
        auto model = rotor();
        model.set_bearings({{1, .3}});
        auto state = evolve(model, make_rotor_state(0, 2), 3).state;
        near(state.hinged(1).angular_momentum(), 2 * std::exp(-.9), 1e-12, "decay");
    });

    test("fixed frame receives spring, bearing and impact support loads", [] {
        auto model = rotor();
        check(model.frame() == 0 && model.body(model.frame()).mass() == 1,
              "the frame is the first ordinary body");
        const auto rest =
            evolve(model, make_rotor_state(), .1,
                   {{{model.frame(), {2, 0, 0}, {}}}, {{model.frame(), {0, 0, 3}, {}}}});
        check(std::holds_alternative<RestingBodyState>(rest.state.body(model.frame())),
              "a force on the frame does not create a free coordinate");
        near(laws::dt_momentum(support_reactions(rest), model.frame()).x, 2, 1e-14,
             "frame forces use the ordinary body force system");
        model.set_springs({{1, model.frame(), 4, 0}});
        const auto initial = make_rotor_state(.2, .3);
        const auto forces = interactions::interaction_forces(model, initial);
        near(laws::dt_angular_momentum(definitions::Forces{forces}, 1).z +
                 laws::dt_angular_momentum(definitions::Forces{forces}, model.frame()).z,
             0, 0, "spring transfers both torques including the frame");
        model.set_bearings({{1, .7}});
        auto result = evolve(model, initial, .1);
        near(result.state.hinged(1).angular_momentum() - .3 +
                 result.diagnostics.support_impulses.interaction.angular_momentum.z,
             0, 1e-14, "spring and bearing angular impulse reaches the frame");
        const auto support = support_reactions(result);
        near(.1 * laws::dt_angular_momentum(support, model.frame()).z,
             result.diagnostics.support_impulses.interaction.angular_momentum.z, 1e-15,
             "mean support torque integrates to support impulse");
        model.set_springs({});
        model.set_bearings({});
        model.set_body_collision_properties(1, CollisionProperties{.5});
        model.set_angular_stops({{1, -1, 1}});
        result = evolve(model, make_rotor_state(0, 4), .5);
        near(result.diagnostics.support_impulses.reaction.angular_momentum.z, 6, 1e-12,
             "stop impulse reaches its frame body");
    });

    test("impact time restitution and energy loss", [] {
        auto model = rotor();
        model.set_body_collision_properties(1, CollisionProperties{.5});
        model.set_angular_stops({{1, -1, 1}});
        EvolutionOptions options;
        options.max_step = .5;
        auto result = evolve(model, make_rotor_state(0, 4), .5, {}, VelocityVerlet{}, options);
        near(result.state.hinged(1).angle(), .5, 1e-12, "remaining travel after impact");
        near(result.state.hinged(1).angular_momentum(), -2, 1e-12, "restitution");
        near(result.diagnostics.contact_energy_loss, 6, 1e-12, "impact energy loss");
        check(result.diagnostics.impacts == 1, "one impact");
    });

    test("multiple impacts cannot tunnel through angular stops", [] {
        auto model = rotor();
        model.set_body_collision_properties(1, CollisionProperties{1});
        model.set_angular_stops({{1, -1, 1}});
        EvolutionOptions options;
        options.max_step = 2;
        auto result = evolve(model, make_rotor_state(0, 10), 2, {}, VelocityVerlet{}, options);
        near(result.state.hinged(1).angle(), 0, 1e-11, "multiple reflection position");
        near(kinetic_energy(model, result.state), 50, 1e-11, "elastic energy");
        check(result.diagnostics.impacts == 10, "ten impacts");
    });

    test("gear connected contact transmits impulse", [] {
        PhysicalModel model{fixture_frame()};
        for (auto body : std::vector<RigidBody>{{"a", 1, {1, 1, 1}}, {"b", 1, {1, 1, 1}}})
            model.add_body(std::move(body));
        for (BodyId id = 1; id < model.bodies().size(); ++id)
            model.add_hinge({id, model.frame(), {}, {0, 0, 1}});
        model.set_gear_meshes({{1, 2, model.frame(), 1, 1, 0}});
        model.set_body_collision_properties(1, CollisionProperties{.5});
        model.set_angular_stops({{1, -1, 1}});
        PhysicalState state;
        state = PhysicalState{{RestingBodyState{}, HingedBodyState{0, 4}, HingedBodyState{0, -4}},
                              state.time()};
        EvolutionOptions options;
        options.max_step = .5;
        auto result = evolve(model, state, .5, {}, VelocityVerlet{}, options);
        near(result.state.hinged(1).angular_momentum(), -2, 1e-12, "first impulse");
        near(result.state.hinged(2).angular_momentum(), 2, 1e-12, "transmitted impulse");
        near(result.diagnostics.contact_energy_loss, 12, 1e-12, "train impact energy");
    });

    test("invalid state and failure contracts", [] {
        auto model = rotor();
        auto state = make_rotor_state();
        rejects([&] {
            evolve(model, state, -1);
        });
        rejects([&] {
            evolve(model, state, 1, {{}, {{2, {0, 0, 2}, {}}}});
        });
        rejects([&] {
            evolve(model, state, 1,
                   {{}, {{1, {0, 0, std::numeric_limits<double>::quiet_NaN()}, {}}}});
        });
        rejects([&] {
            RigidBody bad{"invalid", 1, {0, 0, 0}};
        });
        auto train = demonstration_train(benchmark_bronze_density);
        train.initial_state.hinged(2).set_angle(1);
        rejects([&] {
            evolve(train.model, train.initial_state, 1);
        });
        EvolutionOptions options;
        options.max_substeps = 1;
        rejects([&] {
            evolve(model, state, 1, {}, VelocityVerlet{}, options);
        });
        near(state.time(), 0, 0, "failure leaves input unchanged");
        near(evolve(model, state, 0).state.time(), 0, 0, "zero evolution identity");
        auto huge_time = state;
        huge_time.set_time(1e308);
        rejects([&] {
            evolve(model, huge_time, 1);
        });
        auto gears = demonstration_train(benchmark_bronze_density);
        gears.initial_state.hinged(1).set_angular_momentum(1);
        rejects([&] {
            evolve(gears.model, gears.initial_state, 1);
        });
    });

    test("redundant constraint systems report failure", [] {
        auto train = demonstration_train(benchmark_bronze_density);
        train.model.add_gear_mesh(train.model.gear_meshes()[0]);
        rejects([&] {
            evolve(train.model, train.initial_state, 1);
        });
    });

    test("coupled spring action and reaction", [] {
        PhysicalModel model{fixture_frame()};
        for (auto body : std::vector<RigidBody>{{"a", 1, {1, 1, 1}}, {"b", 1, {2, 2, 2}}})
            model.add_body(std::move(body));
        for (BodyId id = 1; id < model.bodies().size(); ++id)
            model.add_hinge({id, model.frame(), {}, {0, 0, 1}});
        model.set_springs({{1, 2, 4, 0}});
        PhysicalState state;
        state = PhysicalState{{RestingBodyState{}, HingedBodyState{1, 0}, HingedBodyState{0, 0}},
                              state.time()};
        auto result = evolve(model, state, 5).state;
        near(result.hinged(1).angular_momentum() + result.hinged(2).angular_momentum(), 0, 1e-12,
             "internal torque balance");
        near(total_energy(model, result), total_energy(model, state), 6e-5, "spring energy");
    });

    test("pin-and-slot geometry, energy and unwrapped revolutions", [] {
        PhysicalModel model{fixture_frame()};
        for (auto body : std::vector<RigidBody>{{"pin", 1, {1, 1, 1}}, {"slot", 1, {2, 2, 2}}})
            model.add_body(std::move(body));
        for (BodyId id = 1; id < model.bodies().size(); ++id)
            model.add_hinge({id, model.frame(), {}, {0, 0, 1}});
        model.set_pin_and_slots({{1, 2, model.frame(), 1, .11, 0}});
        PhysicalState state;
        state = PhysicalState{
            {RestingBodyState{}, HingedBodyState{0, 1}, HingedBodyState{0, 2 / .89}}, state.time()};
        const auto before = state;
        double E = kinetic_energy(model, state), max_error = 0;
        EvolutionOptions options;
        options.max_step = .01;

        for (int i = 0; i < 1000; ++i) {
            auto result = evolve(model, state, .1, {}, VelocityVerlet{}, options);
            state = result.state;
            double pin = state.hinged(1).angle(), slot = state.hinged(2).angle();
            // Independent Cartesian geometry: pin lies on the slot centreline.
            near((std::cos(pin) - .11) * std::sin(slot) - std::sin(pin) * std::cos(slot), 0, 2e-11,
                 "pin on radial slot");
            max_error = std::max(max_error, std::abs(kinetic_energy(model, state) - E) / E);
        }
        check(max_error < 2e-6, "bounded pin-and-slot energy error");
        check(state.hinged(1).angle() > 100, "continuous unwrapped rotations");
        near(before.hinged(1).angle(), 0, 0, "initial state immutable");
        rejects([] {
            PinAndSlot bad{1, 2, 0, 1, 1, 0};
        });
        auto stopped = model;
        stopped.set_body_collision_properties(1, CollisionProperties{.5});
        stopped.set_angular_stops({{1, -1, 1}});
        rejects([&] {
            evolve(stopped, before, .1);
        });
    });

    test("nonlinear RATTLE second order convergence", [] {
        PhysicalModel model{fixture_frame()};
        for (auto body : std::vector<RigidBody>{{"pin", 1, {1, 1, 1}}, {"slot", 1, {2, 2, 2}}})
            model.add_body(std::move(body));
        for (BodyId id = 1; id < model.bodies().size(); ++id)
            model.add_hinge({id, model.frame(), {}, {0, 0, 1}});
        model.set_pin_and_slots({{1, 2, model.frame(), 1, .11, 0}});
        PhysicalState state;
        state = PhysicalState{
            {RestingBodyState{}, HingedBodyState{0, 1}, HingedBodyState{0, 2 / .89}}, state.time()};
        auto run = [&](double duration) {
            EvolutionOptions options;
            options.max_step = duration;

            return evolve(model, state, 2, {}, VelocityVerlet{}, options).state;
        };
        auto reference = run(.0005);
        auto error = [&](double duration) {
            auto q = run(duration);

            return std::abs(q.hinged(1).angle() - reference.hinged(1).angle());
        };
        check(error(.02) / error(.01) > 3.8, "nonlinear second order error ratio");
    });

#ifdef MECHANICS_ANTIKYTHERA
    test("complete Antikythera train, carrier and astronomical ratios", [] {
        Antikythera train;
        check(train.gears.size() == 35 && train.model.bodies().size() == 22,
              "full reference model");
        definitions::ForceSystem inputs;
        inputs.add(definitions::Torque{train.drive, {0, 0, -.00001}, {}});
        auto state = evolve(train.model, train.initial_state, 10, inputs).state;
        double sun = state.hinged(1).angle();
        check(sun > 1, "physical torque advances calendar from rest");
        near(state.hinged(13).angle() / sun, -5. / 19, 2e-10, "Metonic 5 turns per 19 years");
        near(state.hinged(14).angle() / sun, 1. / 4, 2e-10, "Games 4 years");
        near(state.hinged(16).angle() / sun, -1. / 76, 2e-10, "Callippic 76 years");
        double saros = -4 * (235. / 19) / 223;
        near(state.hinged(18).angle() / sun, saros, 2e-10, "Saros 223 synodic months");
        near(state.hinged(20).angle() / sun, saros / 12, 2e-10, "Exeligmos three Saros cycles");
        const auto &p = train.model.pin_and_slots()[0];
        double carrier = state.hinged(p.carrier()).angle();
        double pin = state.hinged(p.pin()).angle() - carrier,
               slot = state.hinged(p.slot()).angle() - carrier;
        near((p.pin_radius() * std::cos(pin) - p.centre_distance()) * std::sin(slot) -
                 p.pin_radius() * std::sin(pin) * std::cos(slot),
             0, 2e-11, "carried pin geometry");
        // Removing the eccentricity recovers 254 sidereal lunar turns in 19 years.
        // The analytic zero-eccentricity limit is a different assembly. Use
        // the reduced equations here; the real mounted solids were checked above.
        auto circular_model = train.model;
        circular_model.set_solids({});
        const auto eccentric = circular_model.pin_and_slots().front();
        circular_model.set_pin_and_slots(
            {{eccentric.pin(), eccentric.slot(), eccentric.carrier(), eccentric.pin_radius(), 0,
              eccentric.offset_direction()}});
        auto circular = evolve(circular_model, train.initial_state, 3, inputs).state;
        near(circular.hinged(10).angle() / circular.hinged(1).angle(), 254. / 19, 2e-9,
             "mean lunar ratio");
        auto coast = evolve(circular_model, circular, 20).state;
        near(kinetic_energy(circular_model, coast), kinetic_energy(circular_model, circular), 2e-15,
             "linear full-train energy");
    });

    test("astronomical observations, phase geometry and calendar wrapping", [] {
        // Synthetic angles test the observations independently of an assembled
        // mechanism. Real physical trajectories retain all their solid checks.
        Antikythera train;
        train.model.set_solids({});
        auto state = train.initial_state;
        auto phase = [&](double turn) {
            state.hinged(10).set_angle(turn * 2 * std::acos(-1));

            return read_astronomy(train, state);
        };
        auto new_moon = phase(0);
        near(new_moon.illuminated_fraction, 0, 1e-15, "new Moon dark");
        check(new_moon.phase == LunarPhase::New, "new phase name");
        auto quarter = phase(.25);
        near(quarter.illuminated_fraction, .5, 1e-15, "first quarter illumination");
        check(quarter.phase == LunarPhase::FirstQuarter, "first quarter name");
        auto full = phase(.5);
        near(full.illuminated_fraction, 1, 1e-15, "full Moon lit");
        check(full.phase == LunarPhase::Full, "full phase name");
        auto last = phase(.75);
        check(last.phase == LunarPhase::LastQuarter, "last quarter name");
        auto wrapped = phase(-.25);
        near(wrapped.phase_turn, .75, 1e-15, "negative phase wraps");
        check(wrapped.phase == LunarPhase::LastQuarter, "negative last quarter");
        // A white crescent's projected area must agree with the illuminated
        // fraction; the terminator lies at cos(elongation)*the disc edge.
        auto crescent = phase(.05);
        check(crescent.illuminated_fraction < .03, "thin crescent");
        state.hinged(1).set_angle((362.5 / 365) * 2 * std::acos(-1));
        auto egypt = read_astronomy(train, state);
        check(egypt.egyptian_month == 12 && egypt.egyptian_day == 3, "five added Egyptian days");
        state.hinged(1).set_angle(-.1 * 2 * std::acos(-1));
        auto backwards = read_astronomy(train, state);
        near(backwards.solar_longitude, 324, 1e-12, "negative solar longitude");
        near(backwards.calendar_days, -36.52422, 1e-10, "signed calendar days");
        check(!backwards.lunar_speed_departure, "rest has no measured speed departure");
        state.hinged(1).set_angular_momentum(train.model.hinge_inertia(1));
        state.hinged(10).set_angular_momentum(train.model.hinge_inertia(10) * (254. / 19));
        near(*read_astronomy(train, state).lunar_speed_departure, 0, 1e-14, "mean lunar speed");
        auto before = state;
        read_astronomy(train, state);
        near(state.hinged(1).angle(), before.hinged(1).angle(), 0,
             "observation never alters state");
    });

#endif

    test("Corollary III: isolated bodies conserve total linear momentum", [] {
        PhysicalModel model{fixture_frame()};
        for (auto body :
             std::vector<RigidBody>{{"first", 2, {1, 1.5, 2}}, {"second", 3, {2, 3, 4}}})
            model.add_body(std::move(body));
        PhysicalState initial;
        initial = PhysicalState{{RestingBodyState{}, FreeBodyState{{-1, 0, 0}, {}, {1, -2, 3}, {}},
                                 FreeBodyState{{1, 0, 0}, {}, {-4, 5, .5}, {}}},
                                initial.time()};

        const Vec3 force{.4, -.2, .1};
        definitions::ForceSystem inputs;
        inputs = definitions::ForceSystem{
            {{1, force, initial.free(1).position()}, {2, -force, initial.free(2).position()}}};
        const auto initial_momentum = momentum(model, initial);

        auto verify = [&](auto method) {
            auto state = initial;

            for (unsigned step = 0; step < 1000; ++step) {
                inputs = definitions::ForceSystem{
                    {{1, force, state.free(1).position()}, {2, -force, state.free(2).position()}}};
                state = evolve(model, state, .01, inputs, method).state;
            }

            near(math::norm(momentum(model, state) - initial_momentum), 0, 1e-11,
                 "isolated system momentum");
            check(math::norm(state.free(1).momentum() - initial.free(1).momentum()) > 1,
                  "internal forces must change individual momenta");
        };

        verify(SymplecticEuler{});
        verify(VelocityVerlet{});
    });

    test("conservative Verlet energy stays within its quadratic error bound", [] {
        PhysicalModel model{fixture_frame()};
        for (auto body : std::vector<RigidBody>{{"oscillator", 1, {2, 2, 2}}})
            model.add_body(std::move(body));
        for (BodyId id = 1; id < model.bodies().size(); ++id)
            model.add_hinge({id, model.frame(), {}, {0, 0, 1}});
        model.set_springs({{1, model.frame(), 4, 0}});
        PhysicalState initial;
        initial = PhysicalState{{RestingBodyState{}, HingedBodyState{1, 0}}, initial.time()};
        const double initial_energy = total_energy(model, initial);
        const double frequency_squared = model.springs()[0].stiffness() / model.hinge_inertia(1);

        auto maximum_error = [&](double duration, unsigned steps) {
            EvolutionOptions options;
            options.max_step = duration;
            auto state = initial;
            double error = 0;

            for (unsigned step = 0; step < steps; ++step) {
                state = evolve(model, state, duration, {}, VelocityVerlet{}, options).state;
                error = std::max(error, std::abs(total_energy(model, state) - initial_energy));
            }

            // The discrete oscillator has a conserved quadratic modified energy.
            const double relative_bound = frequency_squared * duration * duration / 4;
            const double bound = initial_energy * relative_bound / (1 - relative_bound);
            check(error <= bound + 1e-11, "Verlet energy exceeds the oscillator bound");
            return error;
        };

        const double coarse_error = maximum_error(.04, 2000);
        const double fine_error = maximum_error(.02, 4000);
        check(fine_error <= .26 * coarse_error, "energy error must decrease quadratically");
    });

    test("Lex II and Lex III: momentum derivatives and internal reaction balance", [] {
        const definitions::Forces forces{
            {{{1, {2, 3, -1}, {}}}, {{1, {2, 3, -1}, {}}, {2, {0, 0, 3}, {}}}},
            {{{1, {-1, 4, 2}, {}}}, {{1, {-1, 4, 2}, {}}, {2, {0, 0, -1}, {}}}},
            {{{1, {1, -2, 3}, {}}}, {{1, {1, -2, 3}, {}}, {2, {0, 0, 4}, {}}}}};
        near(math::norm(laws::dt_momentum(forces, 1) - Vec3{2, 5, 4}), 0, 0,
             "Newton II includes all force origins");
        near(math::norm(laws::dt_angular_momentum(forces, 1) - Vec3{2, 5, 4}), 0, 0,
             "Euler II in the world frame");
        near(laws::dt_angular_momentum(forces, 2).z, 6, 0, "Euler II on a hinge axis");

        PhysicalModel model{fixture_frame()};
        for (auto body : std::vector<RigidBody>{{"first", 1, {1, 1, 1}}, {"second", 1, {2, 2, 2}}})
            model.add_body(std::move(body));
        for (BodyId id = 1; id < model.bodies().size(); ++id)
            model.add_hinge({id, model.frame(), {}, {0, 0, 1}});
        model.set_springs({{1, 2, 4, .1}});
        PhysicalState state;
        state = PhysicalState{
            {RestingBodyState{}, HingedBodyState{.6, .7}, HingedBodyState{-.2, -.4}}, state.time()};
        const auto spring_forces = interactions::interaction_forces(model, state);
        check(laws::dt_angular_momentum(definitions::Forces{spring_forces}, 1).z != 0,
              "the spring must exert a nonzero torque");
        near(laws::dt_angular_momentum(definitions::Forces{spring_forces}, 1).z +
                 laws::dt_angular_momentum(definitions::Forces{spring_forces}, 2).z,
             0, 0, "internal spring torque balance");
        const double initial_momentum =
            state.hinged(1).angular_momentum() + state.hinged(2).angular_momentum();
        state = evolve(model, state, 1).state;
        near(state.hinged(1).angular_momentum() + state.hinged(2).angular_momentum(),
             initial_momentum, 1e-12, "spring pair conserves axial momentum");

        PhysicalModel assembly{fixture_frame()};
        for (auto body : std::vector<RigidBody>{
                 {"pin", 1, {1, 1, 1}}, {"slot", 1, {1, 1, 1}}, {"carrier", 1, {2, 2, 2}}})
            assembly.add_body(std::move(body));
        for (BodyId id = 1; id < assembly.bodies().size(); ++id)
            assembly.add_hinge({id, assembly.frame(), {}, {0, 0, 1}});
        assembly.set_gear_meshes({{1, 2, 3, .02, .03, 0}});
        assembly.set_pin_and_slots({{1, 2, 3, .01, .0011, 0}});
        PhysicalState configuration;
        configuration = PhysicalState{[] {
            std::vector<BodyState> bodies(4, HingedBodyState{});
            bodies[0] = RestingBodyState{};
            return bodies;
        }()};
        constraints::ConstraintSystem constraints(assembly);
        constraints.update(configuration);

        // Include the free carrier: a fixed external support would not be internal.
        for (const auto &row : constraints.jacobian) {
            double total_reaction = 0;

            for (double derivative : row)
                total_reaction += mechanics::constraints::reaction_torque(derivative, .7);

            near(total_reaction, 0, 1e-15, "internal constraint reactions including carrier");
        }
    });

    std::cout << "Failures: " << failures << '\n';

    return failures ? 1 : 0;
}
