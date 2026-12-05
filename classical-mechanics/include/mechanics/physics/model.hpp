#pragma once

#include <algorithm>
#include <stdexcept>
#include <vector>

#include <mechanics/math/algebra/matrix.hpp>
#include <mechanics/physics/constraints/angular_stop.hpp>
#include <mechanics/physics/constraints/gear_mesh.hpp>
#include <mechanics/physics/constraints/hinge.hpp>
#include <mechanics/physics/constraints/pin_and_slot.hpp>
#include <mechanics/physics/definitions/rigid_body.hpp>
#include <mechanics/physics/definitions/solid.hpp>
#include <mechanics/physics/interactions/torsional_spring.hpp>
#include <mechanics/physics/interactions/uniform_gravity.hpp>
#include <mechanics/physics/interactions/viscous_bearing.hpp>
#include <mechanics/physics/state.hpp>

namespace mechanics {

class PhysicalModel {
  public:
    explicit PhysicalModel(RigidBody frame) : bodies_{std::move(frame)}, orbital_inertias_(1) {}

    BodyId frame() const { return 0; }
    const std::vector<RigidBody> &bodies() const { return bodies_; }
    const RigidBody &body(BodyId body) const { return bodies_.at(body); }
    BodyId add_body(RigidBody body) {
        bodies_.push_back(std::move(body));
        orbital_inertias_.push_back(0);
        free_body_ids_.push_back(bodies_.size() - 1);
        return bodies_.size() - 1;
    }
    void set_body_collision_properties(BodyId body,
                                       std::optional<definitions::CollisionProperties> properties) {
        bodies_.at(body).set_collision_properties(properties);
    }
    const std::vector<constraints::Hinge> &hinges() const { return hinges_; }
    const constraints::Hinge *hinge(BodyId body) const {
        for (const auto &hinge : hinges_)
            if (hinge.body() == body)
                return &hinge;
        return nullptr;
    }
    void add_hinge(constraints::Hinge hinge) {
        if (hinge.body() == frame() || hinge.body() >= bodies_.size() ||
            hinge.support() >= bodies_.size())
            throw std::invalid_argument("a hinge requires existing moving and supporting bodies");
        if (this->hinge(hinge.body()))
            throw std::invalid_argument("a body already has a hinge");
        for (BodyId support = hinge.support(); this->hinge(support);
             support = this->hinge(support)->support())
            if (this->hinge(support)->support() == hinge.body())
                throw std::invalid_argument("hinge supports cannot form a cycle");
        hinges_.push_back(hinge);
        hinged_body_ids_.insert(
            std::lower_bound(hinged_body_ids_.begin(), hinged_body_ids_.end(), hinge.body()),
            hinge.body());
        free_body_ids_.erase(std::find(free_body_ids_.begin(), free_body_ids_.end(), hinge.body()));
        establish_hinge_inertias();
    }
    double hinge_inertia(BodyId body) const {
        return bodies_.at(body).inertia()(2, 2) + orbital_inertias_.at(body);
    }
    const std::vector<BodyId> &hinged_body_ids() const { return hinged_body_ids_; }
    const std::vector<BodyId> &free_body_ids() const { return free_body_ids_; }

    definitions::Configuration configuration(const PhysicalState &state, BodyId body) const;
    std::vector<definitions::QuantityOfMotion>
    quantities_of_motion(const PhysicalState &state) const;
    definitions::QuantityOfMotion quantity_of_motion(const PhysicalState &state, BodyId body) const;
    math::DenseMatrix hinge_mass_matrix(const PhysicalState &state) const;
    math::DenseMatrix hinge_response(const PhysicalState &state) const;
    std::vector<double> angular_velocities(const PhysicalState &state) const;
    std::vector<double> angular_momenta(const PhysicalState &state,
                                        const std::vector<double> &angular_velocities) const;
    std::vector<std::pair<BodyId, Vec3>> centre_velocity_jacobian(const PhysicalState &state,
                                                                  BodyId body) const;
    bool constant_hinge_mass_matrix() const;

    const UniformGravity &gravity() const { return gravity_; }
    void set_gravity(UniformGravity gravity) { gravity_ = gravity; }
    const std::vector<TorsionalSpring> &springs() const { return springs_; }
    void set_springs(std::vector<TorsionalSpring> actions) {
        for (const auto &action : actions)
            if (action.body() >= bodies_.size() || action.reference() >= bodies_.size() ||
                (action.body() != frame() && !hinge(action.body())) ||
                (action.reference() != frame() && !hinge(action.reference())))
                throw std::invalid_argument(
                    "spring requires existing bodies with the prescribed coordinates");
        springs_ = std::move(actions);
    }
    void add_spring(TorsionalSpring action) {
        if (action.body() >= bodies_.size() || action.reference() >= bodies_.size() ||
            (action.body() != frame() && !hinge(action.body())) ||
            (action.reference() != frame() && !hinge(action.reference())))
            throw std::invalid_argument(
                "spring requires existing bodies with the prescribed coordinates");
        springs_.push_back(std::move(action));
    }
    const std::vector<ViscousBearing> &bearings() const { return bearings_; }
    void set_bearings(std::vector<ViscousBearing> actions) {
        for (const auto &action : actions)
            if (action.body() >= bodies_.size() || action.reference() >= bodies_.size() ||
                action.reference() != frame() ||
                (action.body() != frame() && !hinge(action.body())) ||
                (action.reference() != frame() && !hinge(action.reference())))
                throw std::invalid_argument(
                    "bearing requires existing bodies with the prescribed coordinates");
        bearings_ = std::move(actions);
    }
    void add_bearing(ViscousBearing action) {
        if (action.body() >= bodies_.size() || action.reference() >= bodies_.size() ||
            action.reference() != frame() || (action.body() != frame() && !hinge(action.body())) ||
            (action.reference() != frame() && !hinge(action.reference())))
            throw std::invalid_argument(
                "bearing requires existing bodies with the prescribed coordinates");
        bearings_.push_back(std::move(action));
    }
    const std::vector<IdealGearMesh> &gear_meshes() const { return gear_meshes_; }
    void set_gear_meshes(std::vector<IdealGearMesh> actions) {
        for (const auto &action : actions)
            if (action.first() >= bodies_.size() || action.second() >= bodies_.size() ||
                action.carrier() >= bodies_.size() ||
                (action.first() != frame() && !hinge(action.first())) ||
                (action.second() != frame() && !hinge(action.second())) ||
                (action.carrier() != frame() && !hinge(action.carrier())))
                throw std::invalid_argument(
                    "gear mesh requires existing bodies with the prescribed coordinates");
        gear_meshes_ = std::move(actions);
    }
    void add_gear_mesh(IdealGearMesh action) {
        if (action.first() >= bodies_.size() || action.second() >= bodies_.size() ||
            action.carrier() >= bodies_.size() ||
            (action.first() != frame() && !hinge(action.first())) ||
            (action.second() != frame() && !hinge(action.second())) ||
            (action.carrier() != frame() && !hinge(action.carrier())))
            throw std::invalid_argument(
                "gear mesh requires existing bodies with the prescribed coordinates");
        gear_meshes_.push_back(std::move(action));
    }
    const std::vector<AngularStop> &angular_stops() const { return angular_stops_; }
    void set_angular_stops(std::vector<AngularStop> actions) {
        for (const auto &action : actions)
            if (action.body() >= bodies_.size() || action.reference() >= bodies_.size() ||
                action.reference() != frame() ||
                (action.body() != frame() && !hinge(action.body())) ||
                (action.reference() != frame() && !hinge(action.reference())))
                throw std::invalid_argument(
                    "angular stop requires existing bodies with the prescribed coordinates");
        angular_stops_ = std::move(actions);
    }
    void add_angular_stop(AngularStop action) {
        if (action.body() >= bodies_.size() || action.reference() >= bodies_.size() ||
            action.reference() != frame() || (action.body() != frame() && !hinge(action.body())) ||
            (action.reference() != frame() && !hinge(action.reference())))
            throw std::invalid_argument(
                "angular stop requires existing bodies with the prescribed coordinates");
        angular_stops_.push_back(std::move(action));
    }
    const std::vector<PinAndSlot> &pin_and_slots() const { return pin_and_slots_; }
    void set_pin_and_slots(std::vector<PinAndSlot> actions) {
        for (const auto &action : actions)
            if (action.pin() >= bodies_.size() || action.slot() >= bodies_.size() ||
                action.carrier() >= bodies_.size() ||
                (action.pin() != frame() && !hinge(action.pin())) ||
                (action.slot() != frame() && !hinge(action.slot())) ||
                (action.carrier() != frame() && !hinge(action.carrier())))
                throw std::invalid_argument(
                    "pin-and-slot requires existing bodies with the prescribed coordinates");
        pin_and_slots_ = std::move(actions);
    }
    void add_pin_and_slot(PinAndSlot action) {
        if (action.pin() >= bodies_.size() || action.slot() >= bodies_.size() ||
            action.carrier() >= bodies_.size() ||
            (action.pin() != frame() && !hinge(action.pin())) ||
            (action.slot() != frame() && !hinge(action.slot())) ||
            (action.carrier() != frame() && !hinge(action.carrier())))
            throw std::invalid_argument(
                "pin-and-slot requires existing bodies with the prescribed coordinates");
        pin_and_slots_.push_back(std::move(action));
    }
    const std::vector<Solid> &solids() const { return solids_; }
    void set_solids(std::vector<Solid> actions) {
        for (const auto &action : actions)
            if (action.rotor() >= bodies_.size() || action.carrier() >= bodies_.size() ||
                (action.rigid_body() &&
                 (*action.rigid_body() >= bodies_.size() || *action.rigid_body() == frame() ||
                  hinge(*action.rigid_body()))) ||
                (action.rotor() != frame() && !hinge(action.rotor())) ||
                (action.carrier() != frame() && !hinge(action.carrier())))
                throw std::invalid_argument(
                    "solid requires existing bodies with the prescribed coordinates");
        solids_ = std::move(actions);
    }
    void add_solid(Solid action) {
        if (action.rotor() >= bodies_.size() || action.carrier() >= bodies_.size() ||
            (action.rigid_body() &&
             (*action.rigid_body() >= bodies_.size() || *action.rigid_body() == frame() ||
              hinge(*action.rigid_body()))) ||
            (action.rotor() != frame() && !hinge(action.rotor())) ||
            (action.carrier() != frame() && !hinge(action.carrier())))
            throw std::invalid_argument(
                "solid requires existing bodies with the prescribed coordinates");
        solids_.push_back(std::move(action));
    }

  private:
    void establish_hinge_inertias();

    UniformGravity gravity_{{0, 0, 0}};
    std::vector<TorsionalSpring> springs_;
    std::vector<ViscousBearing> bearings_;
    std::vector<IdealGearMesh> gear_meshes_;
    std::vector<AngularStop> angular_stops_;
    std::vector<PinAndSlot> pin_and_slots_;
    std::vector<Solid> solids_;
    std::vector<RigidBody> bodies_;
    std::vector<constraints::Hinge> hinges_;
    std::vector<double> orbital_inertias_;
    std::vector<BodyId> hinged_body_ids_, free_body_ids_;
};
}
