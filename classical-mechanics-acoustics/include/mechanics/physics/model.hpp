#pragma once

#include <mechanics/math/algebra.hpp>
#include <optional>
#include <string>
#include <vector>

namespace mechanics {
using math::Vec3;
using math::Quaternion;
using BodyId = std::size_t;

// Every quantity is in SI units. These aggregates contain physical definitions,
// never graphics handles, integration coefficients, or constraint Jacobians.
struct RigidBody {
    std::string name;
    double mass{1};
    Vec3 principal_inertia{1,1,1}; // body-frame principal moments, kg m^2
};

// A body restricted to a prescribed axis, either fixed or carried by another
// rotor. For a carried rotor, the carrier includes its orbital inertia.
struct RotatingBody {
    std::string name;
    double inertia{1};
};
struct UniformGravity { Vec3 acceleration{0,-9.81,0}; };
struct TorsionalSpring {
    BodyId body{};
    std::optional<BodyId> reference;
    double stiffness{1};
    double rest_angle{};
};
struct ViscousBearing { BodyId body{}; double coefficient{}; };
struct IdealGearMesh {
    BodyId first{}, second{};
    std::optional<BodyId> carrier;
    double first_radius{}, second_radius{};
    double rolling_constant{}; // r_a(theta_a-theta_c)+r_b(theta_b-theta_c)
};
struct AngularStop {
    BodyId body{};
    double lower{}, upper{};
    double restitution{};
};
// A frictionless pin engages a straight radial slot. Angles are absolute;
// geometry is measured in the carrier frame. The pin's circle encloses the
// slot centre, giving a continuous rotating branch without a dead centre.
struct PinAndSlot {
    BodyId pin{}, slot{};
    std::optional<BodyId> carrier;
    double pin_radius{0.01};
    double centre_distance{0.0011};
    double offset_direction{};
};

struct PhysicalModel {
    std::vector<RigidBody> rigid_bodies;
    std::vector<RotatingBody> rotating_bodies;
    UniformGravity gravity{{0,0,0}};
    std::vector<TorsionalSpring> springs;
    std::vector<ViscousBearing> bearings;
    std::vector<IdealGearMesh> gear_meshes;
    std::vector<AngularStop> angular_stops;
    std::vector<PinAndSlot> pin_and_slots;
};

struct RigidBodyState {
    Vec3 position;
    Quaternion orientation;
    Vec3 linear_momentum;
    Vec3 angular_momentum; // world-frame angular momentum
};
struct RotatingBodyState { double angle{}, angular_momentum{}; };
struct PhysicalState {
    double time{};
    std::vector<RigidBodyState> rigid_bodies;
    std::vector<RotatingBodyState> rotating_bodies;
};
struct PhysicalInputs {
    std::vector<Vec3> forces;  // world frame, additional to model forces
    std::vector<Vec3> torques;
    std::vector<double> rotating_torques;
};

void validate_model(const PhysicalModel& model);
void validate_state(const PhysicalModel& model,const PhysicalState& state);
double kinetic_energy(const PhysicalModel& model,const PhysicalState& state);
double potential_energy(const PhysicalModel& model,const PhysicalState& state);
double total_energy(const PhysicalModel& model,const PhysicalState& state);
Vec3 linear_momentum(const PhysicalState& state);
Vec3 angular_momentum(const PhysicalState& state); // about world origin
double angular_velocity(const RotatingBody& body,const RotatingBodyState& state);
Vec3 angular_velocity(const RigidBody& body,const RigidBodyState& state);

} // namespace mechanics
