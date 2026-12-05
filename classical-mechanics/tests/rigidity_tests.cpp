#include <cmath>
#include <iostream>
#include <stdexcept>

#include <mechanics/physics/constraints/hinge.hpp>
#include <mechanics/physics/constraints/rigidity.hpp>
#include <mechanics/physics/definitions/force.hpp>
#include <mechanics/physics/definitions/rigid_body.hpp>
#include <mechanics/physics/kinematics/rigid_motion.hpp>
#include <mechanics/physics/laws/motion.hpp>
#include <mechanics/physics/model.hpp>
#include <mechanics/physics/observables/energy.hpp>
#include <mechanics/physics/observables/momentum.hpp>

namespace {

using mechanics::math::Vec3;
namespace definitions = mechanics::definitions;
namespace kinematics = mechanics::kinematics;
namespace math = mechanics::math;


void near(Vec3 a, Vec3 b, const char *condition) {
    if (!math::finite(a) || math::norm(a - b) > 2e-12 * std::max(1., math::norm(b)))
        throw std::runtime_error(condition);
}


void near(double a, double b, const char *condition) {
    if (!std::isfinite(a) || std::abs(a - b) > 2e-12 * std::max(1., std::abs(b)))
        throw std::runtime_error(condition);
}


void particle_and_rigid_motion_agree(bool off_centre) {
    const definitions::DiscreteMatter particles{std::vector<definitions::Particle>{
        {2, {-.8, .2, .3}}, {3, {.7, -.3, .1}}, {1, {.2, .9, -.4}}, {4, {-.1, -.2, .8}}}};
    const mechanics::RigidBody body{"aggregate", definitions::Matter{particles},
                                    off_centre ? std::optional<Vec3>{{.3, -.6, .2}} : std::nullopt};
    const auto &distribution = body.mass_distribution();
    const Vec3 reference_point = body.reference_point();
    const definitions::Configuration configuration{
        {1, -2, 3}, math::Quaternion::axis_angle(Vec3{1, 2, -3} / std::sqrt(14.), .7)};
    const Vec3 reference_velocity{.8, -.5, 1.2}, rotation{-.4, .7, .3};
    Vec3 momentum, centre_angular_momentum, reference_angular_momentum;
    double particle_energy = 0;
    definitions::ForceSystem external;
    double particle_power = 0;

    for (const auto &particle :
         std::get<definitions::DiscreteMatter>(body.matter()->representation()).particles()) {
        const auto position =
            kinematics::RigidPlacement{body, configuration}.point_position(particle.position());
        const auto offset = position - configuration.position();
        const auto velocity = reference_velocity + math::cross(rotation, offset);
        const definitions::Particle world_particle{particle.mass(), position};
        momentum += world_particle.momentum(velocity);
        const auto centre_position =
            configuration.position() +
            configuration.orientation().rotate(distribution.centre_of_mass() - reference_point);
        centre_angular_momentum += world_particle.angular_momentum(velocity, centre_position);
        reference_angular_momentum +=
            world_particle.angular_momentum(velocity, configuration.position());
        particle_energy += .5 * particle.mass() * math::dot(velocity, velocity);
        const Vec3 force{particle.mass() * .3, position.z * .7, -position.x * .2};
        external.add(definitions::Force{0, force, position});
        particle_power += math::dot(force, velocity);
    }

    const definitions::QuantityOfMotion motion{momentum, centre_angular_momentum};
    const auto rigid_motion =
        kinematics::RigidMotion::from_velocities(body, configuration, reference_velocity, rotation)
            .quantity_of_motion();
    near(rigid_motion.momentum(), motion.momentum(),
         "rigid quantity of motion equals the particle sum");
    near(rigid_motion.angular_momentum(), motion.angular_momentum(),
         "rigid angular momentum at the centre of mass equals the particle sum");

    const auto centre_offset =
        configuration.orientation().rotate(distribution.centre_of_mass() - reference_point);
    const auto centre_velocity = reference_velocity + math::cross(rotation, centre_offset);
    const auto material_rotation = configuration.orientation().conjugate().rotate(rotation);
    near(motion.momentum(), distribution.mass() * centre_velocity,
         "rigid momentum equals the particle sum");
    near(reference_angular_momentum,
         motion.angular_momentum_about(configuration.position(),
                                       configuration.position() + centre_offset),
         "angular momentum includes the moving reference coupling");
    near(particle_energy,
         .5 * distribution.mass() * math::dot(centre_velocity, centre_velocity) +
             .5 * math::dot(material_rotation, distribution.inertia() * material_rotation),
         "rigid kinetic energy equals the particle sum");
    near(kinematics::RigidMotion{body, configuration, motion}.angular_velocity(), rotation,
         "particle quantities of motion recover the rigid angular velocity");
    near(kinematics::RigidMotion{body, configuration, motion}.reference_velocity(),
         reference_velocity, "particle quantities of motion recover the reference velocity");

    const definitions::Forces forces{{}, {}, external};
    const auto resultant = mechanics::laws::dt_momentum(forces, 0);
    const auto torque = mechanics::laws::dt_angular_momentum(forces, 0, configuration.position());
    near(particle_power, math::dot(resultant, reference_velocity) + math::dot(torque, rotation),
         "particle force power equals reduced rigid-body force power");
    const auto reference_inertia = body.inertia();
    near(reference_angular_momentum,
         configuration.orientation().rotate(reference_inertia * material_rotation) +
             distribution.mass() * math::cross(centre_offset, reference_velocity),
         "Steiner inertia retains the translation-rotation coupling");
}


void carrier_inertia_and_coupling_equal_particle_sums() {
    std::vector<definitions::Particle> centred_particles, eccentric_particles;
    for (double x : {-.5, .5})
        for (double y : {-.5, .5})
            for (double z : {-.5, .5}) {
                centred_particles.emplace_back(.125, Vec3{x, y, z});
                eccentric_particles.emplace_back(.125, Vec3{1 + x, y, z});
            }
    mechanics::PhysicalModel model{mechanics::RigidBody{"frame", 1, {1, 1, 1}}};
    model.add_body({"carrier", definitions::Matter{centred_particles}, Vec3{}});
    model.add_body({"eccentric child", definitions::Matter{eccentric_particles}, Vec3{}});
    model.add_hinge({1, 0, {}, {0, 0, 1}});
    model.add_hinge({2, 1, {2, 0, 0}, {0, 0, 1}});
    mechanics::PhysicalState state{{mechanics::RestingBodyState{},
                                    mechanics::HingedBodyState{.4, 0},
                                    mechanics::HingedBodyState{-.7, 0}}};
    const std::vector<double> angular_velocities{0, .8, -.3};
    const auto form = model.hinge_mass_matrix(state);
    near(form(1, 1), 4.5, "carrier inertia includes the carried mass by Steiner");
    near(form(2, 2), 1.5, "eccentric child inertia is about its hinge point");
    near(form(1, 2), 2 * std::cos(1.1), "moving reference supplies the off-diagonal coupling");
    near(form(2, 1), form(1, 2), "the kinetic mass form is symmetric");
    const auto momenta = model.angular_momenta(state, angular_velocities);
    for (const auto body : model.hinged_body_ids())
        state.hinged(body).set_angular_momentum(momenta[body]);
    const auto recovered = model.angular_velocities(state);
    near(recovered[1], angular_velocities[1], "carrier momentum recovers its angular velocity");
    near(recovered[2], angular_velocities[2], "child momentum recovers its angular velocity");

    double particle_energy = 0;
    Vec3 particle_momentum, particle_angular_momentum;
    for (const auto body : model.hinged_body_ids()) {
        const auto configuration = model.configuration(state, body);
        Vec3 centre_velocity;
        for (const auto &[coordinate, derivative] : model.centre_velocity_jacobian(state, body))
            centre_velocity += angular_velocities[coordinate] * derivative;
        const auto rotation = configuration.orientation().rotate({0, 0, angular_velocities[body]});
        const auto centre =
            kinematics::RigidPlacement{model.body(body), configuration}.centre_of_mass_position();
        const auto &matter =
            std::get<definitions::DiscreteMatter>(model.body(body).matter()->representation());
        for (const auto &particle : matter.particles()) {
            const auto position =
                kinematics::RigidPlacement{model.body(body), configuration}.point_position(
                    particle.position());
            const auto velocity = centre_velocity + math::cross(rotation, position - centre);
            particle_energy += .5 * particle.mass() * math::dot(velocity, velocity);
            const definitions::Particle world_particle{particle.mass(), position};
            particle_momentum += world_particle.momentum(velocity);
            particle_angular_momentum += world_particle.angular_momentum(velocity, {});
        }
    }
    near(mechanics::observables::kinetic_energy(model, state), particle_energy,
         "coupled rigid-body kinetic energy is the particle sum");
    near(mechanics::observables::momentum(model, state), particle_momentum,
         "hinged linear momentum is the particle sum");
    near(mechanics::observables::angular_momentum(model, state), particle_angular_momentum,
         "hinged world angular momentum is the particle sum");
    near(momenta[1] + momenta[2], particle_angular_momentum.z,
         "conjugate hinge momentum includes the carried matter through kinematics");
}


void moving_hinge_recovers_particle_angular_velocity() {
    std::vector<definitions::Particle> particles;
    for (double x : {-.5, .5})
        for (double y : {-.5, .5})
            for (double z : {-.5, .5})
                particles.emplace_back(.125, Vec3{1 + x, y, z});
    const mechanics::RigidBody body{"eccentric hinged box",
                                    definitions::Matter{std::move(particles)}, Vec3{}};

    for (const auto orientation :
         {math::Quaternion{}, math::Quaternion::axis_angle(Vec3{1, 2, -3} / std::sqrt(14.), .7)}) {
        const definitions::Configuration configuration{{.3, -.7, .2}, orientation};
        for (const auto support_rotation : {Vec3{}, Vec3{.2, -.4, .7}})
            for (const auto reference_velocity : {Vec3{}, Vec3{0, 1, 0}, Vec3{.3, -.7, .8}})
                for (double relative_rotation : {0., -.8, 1.3}) {
                    const auto axis = orientation.rotate({0, 0, 1});
                    const auto rotation = support_rotation + relative_rotation * axis;
                    Vec3 angular_momentum;
                    const auto &matter =
                        std::get<definitions::DiscreteMatter>(body.matter()->representation());
                    for (const auto &particle : matter.particles()) {
                        const auto position =
                            kinematics::RigidPlacement{body, configuration}.point_position(
                                particle.position());
                        const auto velocity =
                            reference_velocity +
                            math::cross(rotation, position - configuration.position());
                        angular_momentum +=
                            definitions::Particle{particle.mass(), position}.angular_momentum(
                                velocity, configuration.position());
                    }
                    const mechanics::HingedBodyState state{.2, math::dot(axis, angular_momentum)};
                    near(kinematics::HingedMotion{body, state}.angular_velocity_relative_to_support(
                             configuration, reference_velocity, support_rotation),
                         relative_rotation,
                         "moving hinge angular velocity agrees with its particle aggregate");
                }
    }
}


void particle_positions_follow_the_rigid_configuration() {
    const definitions::DiscreteMatter particles{std::vector<definitions::Particle>{
        {2, {-.8, .2, .3}}, {3, {.7, -.3, .1}}, {1, {.2, .9, -.4}}}};
    const Vec3 reference{.2, -.1, .3}, translation{1, 2, -3}, rotation{0, 0, 2};
    const mechanics::RigidBody body{"sample", definitions::Matter{particles}, reference};
    const definitions::Configuration configuration{{.3, -.2, .7},
                                                   math::Quaternion::axis_angle({0, 0, 1}, .4)};
    const auto motion =
        kinematics::RigidMotion::from_velocities(body, configuration, translation, rotation)
            .quantity_of_motion();
    const double interval = 1e-6;
    const definitions::Configuration before{configuration.position() - interval * translation,
                                            math::Quaternion::axis_angle({0, 0, 1}, -2 * interval) *
                                                configuration.orientation()};
    const definitions::Configuration after{configuration.position() + interval * translation,
                                           math::Quaternion::axis_angle({0, 0, 1}, 2 * interval) *
                                               configuration.orientation()};

    for (const auto &particle : particles.particles()) {
        const auto derivative =
            (kinematics::RigidPlacement{body, after}.point_position(particle.position()) -
             kinematics::RigidPlacement{body, before}.point_position(particle.position())) /
            (2 * interval);
        const auto rigid_velocity =
            kinematics::RigidMotion{body, configuration, motion}.point_velocity(
                particle.position());
        if (math::norm(derivative - rigid_velocity) > 2e-9)
            throw std::runtime_error(
                "particle velocities are derivatives of the rigid configuration");
    }

    std::vector<Vec3> placed_particles;
    for (const auto &particle : particles.particles())
        placed_particles.push_back(
            kinematics::RigidPlacement{body, configuration}.point_position(particle.position()));

    if (!mechanics::constraints::Rigidity{particles}.holds(placed_particles, 2e-12))
        throw std::runtime_error("the parametrization satisfies rigidity");
}


void hinge_parametrization_follows_its_support() {
    const definitions::Configuration support{
        {1, -2, 3}, math::Quaternion::axis_angle(Vec3{1, 2, -3} / std::sqrt(14.), .7)};
    const Vec3 support_reference{.3, -.4, .2};

    for (Vec3 axis :
         {Vec3{0, 0, 1}, Vec3{0, 0, -1}, Vec3{1, 0, 0}, Vec3{1, 2, -3} / std::sqrt(14.)}) {
        const mechanics::constraints::Hinge hinge{1, 0, {.4, .2, -.1}, axis};
        const auto world_point =
            support.position() + support.orientation().rotate(hinge.point() - support_reference);
        const auto world_axis = support.orientation().rotate(axis);

        for (double angle : {-.7, 0., 2.1}) {
            const auto configuration = kinematics::configuration_about_axis(
                angle, hinge.axis(), hinge.point(), support, support_reference);
            near(configuration.orientation().squared_norm(), 1,
                 "hinge orientations are unit quaternions");
            near(configuration.position(), world_point,
                 "hinge point stays attached to its support");
            near(configuration.position() + configuration.orientation().rotate({0, 0, .8}),
                 world_point + .8 * world_axis,
                 "every point on the hinge axis stays fixed in its support");
            const auto zero = kinematics::configuration_about_axis(0, hinge.axis(), hinge.point(),
                                                                   support, support_reference);
            near(configuration.orientation().rotate({.3, -.2, .1}),
                 math::Quaternion::axis_angle(world_axis, angle)
                     .rotate(zero.orientation().rotate({.3, -.2, .1})),
                 "the remaining coordinate is rotation about the support's hinge axis");
        }
    }
}

}


int main() {
    try {
        carrier_inertia_and_coupling_equal_particle_sums();
        moving_hinge_recovers_particle_angular_velocity();
        particle_and_rigid_motion_agree(false);
        particle_and_rigid_motion_agree(true);
        particle_positions_follow_the_rigid_configuration();
        hinge_parametrization_follows_its_support();
        std::cout << "PASS particle aggregates and rigid-body quantities of motion agree\n";
    } catch (const std::exception &error) {
        std::cerr << "FAIL " << error.what() << '\n';
        return 1;
    }
}
