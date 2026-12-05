#include <mechanics/physics/laws.hpp>
#include <algorithm>

namespace mechanics {
Vec3 gravitational_force(const UniformGravity& law,const RigidBody& body) {
    return body.mass*law.acceleration;
}
double spring_deformation(const TorsionalSpring& law,const PhysicalState& state) {
    double deformation=state.rotating_bodies.at(law.body).angle-law.rest_angle;
    if(law.reference) deformation-=state.rotating_bodies.at(*law.reference).angle;
    return deformation;
}
double spring_torque(const TorsionalSpring& law,const PhysicalState& state) {
    return -law.stiffness*spring_deformation(law,state);
}
double bearing_torque(const ViscousBearing& law,const RotatingBody& body,const RotatingBodyState& state) {
    return -law.coefficient*angular_velocity(body,state);
}
double rebound_speed(const AngularStop& law,double incoming_normal_speed) {
    return std::max(0.0,-law.restitution*incoming_normal_speed);
}
}
