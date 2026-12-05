#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include <mechanics/physics/constraints/hinge.hpp>
#include <mechanics/physics/definitions/force.hpp>
#include <mechanics/physics/definitions/motion.hpp>
#include <mechanics/physics/definitions/rigid_body.hpp>
#include <mechanics/physics/kinematics/rigid_motion.hpp>
#include <mechanics/physics/laws/collision.hpp>
#include <mechanics/physics/laws/motion.hpp>
#include <mechanics/physics/model.hpp>

using namespace mechanics;


namespace {

void near(double actual, double expected, const char *condition) {
    if (!std::isfinite(actual) || std::abs(actual - expected) > 1e-12)
        throw std::runtime_error(condition);
}


template <class Construction> void rejects(Construction construction, const char *condition) {
    try {
        construction();
    } catch (const std::invalid_argument &) {
        return;
    }
    throw std::runtime_error(condition);
}


void constructors_establish_domains() {
    static_assert(!std::is_aggregate_v<definitions::Particle>);
    static_assert(!std::is_default_constructible_v<definitions::Particle>);
    static_assert(!std::is_aggregate_v<definitions::Force>);
    static_assert(!std::is_default_constructible_v<definitions::Force>);
    static_assert(!std::is_aggregate_v<definitions::Torque>);
    static_assert(!std::is_default_constructible_v<definitions::Torque>);
    static_assert(!std::is_aggregate_v<definitions::DiscreteMatter>);
    static_assert(!std::is_default_constructible_v<definitions::DiscreteMatter>);
    static_assert(!std::is_aggregate_v<definitions::ContinuousMatter>);
    static_assert(!std::is_default_constructible_v<definitions::ContinuousMatter>);
    static_assert(!std::is_aggregate_v<definitions::Matter>);
    static_assert(!std::is_default_constructible_v<definitions::Matter>);
    static_assert(!std::is_aggregate_v<definitions::Configuration>);
    static_assert(!std::is_aggregate_v<definitions::QuantityOfMotion>);
    static_assert(!std::is_aggregate_v<definitions::Forces>);
    static_assert(!std::is_aggregate_v<definitions::ForceSystem>);
    static_assert(
        std::is_same_v<decltype(std::declval<const definitions::ForceSystem &>().forces()),
                       const std::vector<definitions::Force> &>);

    static_assert(!std::is_aggregate_v<definitions::RigidBody>);
    static_assert(!std::is_default_constructible_v<definitions::RigidBody>);
    static_assert(!std::is_aggregate_v<constraints::Hinge>);
    static_assert(!std::is_default_constructible_v<constraints::Hinge>);
    rejects(
        [] {
            definitions::RigidBody body{
                "degenerate", definitions::Matter{std::vector<definitions::Particle>{{1, {}}}}};
        },
        "singular spatial inertia bypasses the rigid-body constructor");
    rejects(
        [] {
            constraints::Hinge hinge{1, 1, {}, {0, 0, 1}};
        },
        "self hinge exists");
    rejects(
        [] {
            constraints::Hinge hinge{1, 0, {}, {0, 0, 2}};
        },
        "nonunit hinge axis exists");
    static_assert(!std::is_aggregate_v<definitions::Solid>);
    static_assert(!std::is_default_constructible_v<definitions::Solid>);
    static_assert(!std::is_default_constructible_v<TorsionalSpring>);
    static_assert(!std::is_default_constructible_v<ViscousBearing>);
    static_assert(!std::is_default_constructible_v<IdealGearMesh>);
    static_assert(!std::is_default_constructible_v<AngularStop>);
    static_assert(!std::is_default_constructible_v<PinAndSlot>);
    static_assert(
        std::is_same_v<decltype(std::declval<PhysicalState &>().body(0)), const BodyState &>);
    rejects(
        [] {
            TorsionalSpring spring{1, 1, 4, 0};
        },
        "self spring exists");
    rejects(
        [] {
            ViscousBearing bearing{1, -1};
        },
        "negative viscosity exists");
    rejects(
        [] {
            IdealGearMesh mesh{1, 2, 0, 0, 1, 0};
        },
        "zero gear radius exists");
    rejects(
        [] {
            AngularStop stop{1, 1, -1, 0};
        },
        "unordered angular stop exists");
    rejects(
        [] {
            PinAndSlot coupling{1, 2, 0, 1, 1, 0};
        },
        "nonrotating pin branch exists");
    rejects(
        [] {
            Solid solid{"volume", {}};
        },
        "solid without a region exists");
    PhysicalModel model{RigidBody{"frame", 1, {1, 1, 1}}};
    model.add_body(RigidBody{"first", 1, {1, 1, 1}});
    model.add_body(RigidBody{"second", 1, {1, 1, 1}});
    model.add_hinge({1, 2, {}, {0, 0, 1}});
    rejects(
        [&] {
            model.add_hinge({2, 1, {}, {0, 0, 1}});
        },
        "cyclic hinge support exists");
    rejects(
        [&] {
            model.add_spring({1, 99, 4, 0});
        },
        "missing spring support exists");
    near(model.springs().size(), 0, "failed attachment changes the model");
    static_assert(!std::is_default_constructible_v<CollisionProperties>);
    for (const auto restitution : {-1., 1.1, std::numeric_limits<double>::infinity()})
        rejects(
            [&] {
                CollisionProperties properties{restitution};
            },
            "invalid body restitution exists");
    near(laws::collision_restitution(CollisionProperties{.8}, CollisionProperties{.3}), .3,
         "the less elastic body controls collision restitution");
    near(laws::collision_restitution({}, CollisionProperties{.3}), .3,
         "absent restitution is neutral under minimum");
    near(laws::collision_restitution({}, {}), 1, "two undeclared bodies rebound elastically");
    near(laws::separation_speed({}, CollisionProperties{.3}, -2), .6,
         "Newton restitution uses the two material bodies");
    near(laws::separation_speed({}, {}, 2), 0, "separating contact acquires no impact");
    const double infinity = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (double mass : {0., -1., infinity, nan})
        rejects(
            [&] {
                definitions::Particle particle{mass, {}};
            },
            "invalid particle mass exists");
    for (double invalid : {infinity, nan}) {
        rejects(
            [&] {
                definitions::Particle particle{1, {invalid, 0, 0}};
            },
            "nonfinite particle position exists");
        rejects(
            [&] {
                definitions::Force force{0, {0, invalid, 0}, {}};
            },
            "nonfinite force exists");
        rejects(
            [&] {
                definitions::Force force{0, {}, {0, 0, invalid}};
            },
            "nonfinite force point exists");
        rejects(
            [&] {
                definitions::Torque torque{0, {invalid, 0, 0}, {}};
            },
            "nonfinite torque exists");
        rejects(
            [&] {
                definitions::Torque torque{0, {}, {invalid, 0, 0}};
            },
            "nonfinite torque reference exists");
        rejects(
            [&] {
                definitions::QuantityOfMotion motion{{invalid, 0, 0}, {}};
            },
            "nonfinite momentum exists");
        rejects(
            [&] {
                definitions::QuantityOfMotion motion{{}, {invalid, 0, 0}};
            },
            "nonfinite angular momentum exists");
    }
    const double largest_mass = std::numeric_limits<double>::max();
    rejects(
        [&] {
            definitions::RigidBody body{
                "unrepresentable reference inertia",
                definitions::ContinuousMatter{*math::solid_box({1, 1, 1}), 1},
                math::Vec3{largest_mass, 0, 0}};
        },
        "rigid body with unrepresentable reference inertia exists");
    rejects(
        [&] {
            definitions::DiscreteMatter matter{
                std::vector<definitions::Particle>{{largest_mass, {}}, {largest_mass, {}}}};
        },
        "aggregate with unrepresentable mass exists");
    rejects(
        [&] {
            definitions::ContinuousMatter matter{*math::solid_box({2, 2, 2}), largest_mass};
        },
        "continuous matter with unrepresentable mass exists");
    rejects(
        [] {
            definitions::Matter empty{std::vector<definitions::Particle>{}};
        },
        "empty particle aggregate exists");
    for (double density : {0., -1., infinity, nan})
        rejects(
            [&] {
                definitions::ContinuousMatter matter{*math::solid_box({1, 1, 1}), density};
            },
            "invalid density exists");
    rejects(
        [] {
            definitions::Configuration configuration{{}, {2, 0, 0, 0}};
        },
        "nonunit orientation exists");
    rejects(
        [&] {
            definitions::Configuration configuration{{nan, 0, 0}, {}};
        },
        "nonfinite configuration exists");
    rejects(
        [] {
            math::Line axis{{}, {}};
        },
        "zero direction defines an axis");
}


void particle_box_converges_to_continuous_matter() {
    const math::Vec3 dimensions{1.2, .8, 1.6}, centre{.3, -.7, 1.1};
    constexpr double density = 2.5;
    auto prisms = math::solid_box(dimensions)->pieces();
    for (auto &prism : prisms) {
        for (auto &vertex : prism.polygon) {
            vertex.x += centre.x;
            vertex.y += centre.y;
        }
        prism.lower += centre.z;
        prism.upper += centre.z;
    }
    const definitions::ContinuousMatter continuum{math::Region{std::move(prisms)}, density};
    const auto &exact = continuum.mass_distribution();
    const std::array<std::array<unsigned, 3>, 3> grids{{{10, 10, 10}, {20, 20, 25}, {40, 50, 50}}};
    const std::array<std::size_t, 3> counts{1000, 10000, 100000};
    double previous_error = std::numeric_limits<double>::infinity();
    double previous_spacing_squared = std::numeric_limits<double>::infinity();

    for (std::size_t sample = 0; sample < grids.size(); ++sample) {
        const auto grid = grids[sample];
        const math::Vec3 spacing{dimensions.x / grid[0], dimensions.y / grid[1],
                                 dimensions.z / grid[2]};
        std::vector<definitions::Particle> particles;
        particles.reserve(counts[sample]);
        for (unsigned i = 0; i < grid[0]; ++i)
            for (unsigned j = 0; j < grid[1]; ++j)
                for (unsigned k = 0; k < grid[2]; ++k)
                    particles.emplace_back(exact.mass() / counts[sample],
                                           centre +
                                               math::Vec3{(i + .5) * spacing.x - dimensions.x / 2,
                                                          (j + .5) * spacing.y - dimensions.y / 2,
                                                          (k + .5) * spacing.z - dimensions.z / 2});
        if (particles.size() != counts[sample])
            throw std::runtime_error("particle box has the requested sample count");
        const definitions::DiscreteMatter aggregate{std::move(particles)};
        const auto &approximation = aggregate.mass_distribution();
        constexpr double summation_roundoff = 2e-11;
        if (std::abs(approximation.mass() / exact.mass() - 1) > summation_roundoff ||
            math::norm(approximation.centre_of_mass() - exact.centre_of_mass()) >
                summation_roundoff)
            throw std::runtime_error(
                "particle box mass and centre converge to the exact integrals");

        double inertia_error = 0;
        for (std::size_t i = 0; i < 3; ++i) {
            inertia_error += exact.inertia()(i, i) - approximation.inertia()(i, i);
            for (std::size_t j = 0; j < 3; ++j)
                if (i != j && std::abs(approximation.inertia()(i, j) - exact.inertia()(i, j)) >
                                  summation_roundoff)
                    throw std::runtime_error("particle box products of inertia converge");
        }
        const double spacing_squared = math::dot(spacing, spacing);
        // Midpoint samples omit each cell's intrinsic inertia: trace(I) loses m h²/6.
        const double expected_error = exact.mass() * spacing_squared / 6;
        if (!(inertia_error > 0 && inertia_error < previous_error) ||
            std::abs(inertia_error / expected_error - 1) > 2e-7)
            throw std::runtime_error("particle box inertia converges with second-order cell size");
        if (sample > 0 && std::abs((previous_error / inertia_error) /
                                       (previous_spacing_squared / spacing_squared) -
                                   1) > 2e-7)
            throw std::runtime_error("refined particle boxes retain second-order convergence");

        const definitions::RigidBody discrete_body{"particle box", definitions::Matter{aggregate}};
        const definitions::RigidBody continuous_body{"continuous box",
                                                     definitions::Matter{continuum}};
        const definitions::Configuration configuration{{}, {}};
        const definitions::QuantityOfMotion motion{{.2, -.3, .7}, {.4, -.6, .8}};
        const auto discrete_rotation =
            mechanics::kinematics::RigidMotion{discrete_body, configuration, motion}
                .angular_velocity();
        const auto continuous_rotation =
            mechanics::kinematics::RigidMotion{continuous_body, configuration, motion}
                .angular_velocity();
        if (math::norm(discrete_rotation - continuous_rotation) >
            3 * spacing_squared * math::norm(continuous_rotation))
            throw std::runtime_error(
                "particle and continuous rigid bodies converge in their motion");
        previous_error = inertia_error;
        previous_spacing_squared = spacing_squared;
    }
}


void torque_transfer_agrees_with_force_actions() {
    const definitions::Force force{3, {2, 4, -1}, {2, 1, -.5}};
    const math::Vec3 point{1, -2, .4}, centre{-.3, .5, 1.2};
    const definitions::Torque torque{3, force.torque_about(point), point};
    near(math::norm(torque.about(centre, force.vector()).vector() - force.torque_about(centre)), 0,
         "torque transfer to the centre of mass agrees with the applied force");
    near(math::norm(torque.about(centre, force.vector()).about(point, force.vector()).vector() -
                    torque.vector()),
         0, "torque transfer is reversible");
    const definitions::Torque motor{3, {1, -2, 3}, point};
    near(math::norm(motor.about(centre).vector() - motor.vector()), 0,
         "a direct turning action is independent of reference point");
    const math::Line axis{point, {0, 0, 2}};
    near(force.torque_about(axis), force.torque_about(point).z,
         "axial torque is the component along the oriented axis");
    const auto line = force.line_of_action();
    near(math::norm(line.point() - force.point_of_application()), 0,
         "line of action passes through the application point");
    near(math::norm(math::cross(line.direction(), force.vector())), 0,
         "line of action follows the force direction");
    near(math::norm(line.direction()), 1, "line direction is unit length");
    const auto axis_torque = force.torque_about(axis);
    near(force.torque_about(math::Line{point + 7 * axis.direction(), axis.direction()}),
         axis_torque, "axial torque is independent of the point chosen on the axis");
    const definitions::Force zero{0, {}, {}};
    near(zero.magnitude(), 0, "zero force is an admissible action");
    rejects(
        [&] {
            zero.line_of_action();
        },
        "zero force has an invented line of action");
}
}


int main() {
    try {
        constructors_establish_domains();
        particle_box_converges_to_continuous_matter();
        torque_transfer_agrees_with_force_actions();
        const definitions::DiscreteMatter particles{
            std::vector<definitions::Particle>{{2, {-1, 0, 0}}, {2, {1, 0, 0}}}};
        const auto discrete = definitions::Matter{particles}.mass_distribution();
        near(discrete.mass(), 4, "particle masses add");
        near(math::norm(discrete.centre_of_mass()), 0, "particle centre of mass");
        near(discrete.inertia()(0, 0), 0, "particles on axis have no axial inertia");
        near(discrete.inertia()(1, 1), 4, "particle transverse inertia");
        near(discrete.inertia_about({1, 0, 0})(1, 1), 8, "Steiner from particle distribution");

        const definitions::ContinuousMatter box{*math::solid_box({1, 2, 3}), 5};
        const auto continuous = box.mass_distribution();
        near(continuous.mass(), 30, "box mass from density and occupied volume");
        near(continuous.inertia()(0, 0), 32.5, "box x inertia");
        near(continuous.inertia()(1, 1), 25, "box y inertia");
        near(continuous.inertia()(2, 2), 12.5, "box z inertia");

        const definitions::Particle particle{2, {1, 0, 0}};
        near(particle.momentum({0, 3, 0}).y, 6, "particle quantity of motion");
        near(particle.angular_momentum({0, 3, 0}, {}).z, 6,
             "particle angular momentum about point");
        const definitions::Force force{3, {0, 4, 0}, {2, 0, 0}};
        near(force.torque_about(math::Vec3{1, 0, 0}).z, 4, "force torque about point");
        const definitions::Forces forces{
            {{force}}, {{}, {{3, {0, 0, -1}, {}}}}, {{}, {{3, {0, 0, 2}, {}}}}};
        near(laws::dt_momentum(forces, 3).y, 4, "Lex II includes impressed force");
        near(laws::dt_angular_momentum(forces, 3, {1, 0, 0}).z, 5,
             "Euler II includes force torque and every torque origin");
        std::cout << "Matter, quantity of motion and impressed force definitions passed\n";
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
