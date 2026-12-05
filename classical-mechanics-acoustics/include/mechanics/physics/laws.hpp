#pragma once
#include <mechanics/physics/model.hpp>

namespace mechanics {
// Physical law evaluations: no time step, solver, Jacobian or graphics data.
Vec3 gravitational_force(const UniformGravity&,const RigidBody&);
double spring_deformation(const TorsionalSpring&,const PhysicalState&);
double spring_torque(const TorsionalSpring&,const PhysicalState&);
double bearing_torque(const ViscousBearing&,const RotatingBody&,const RotatingBodyState&);
double rebound_speed(const AngularStop&,double incoming_normal_speed);
}
