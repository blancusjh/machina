#include <mechanics/physics/model.hpp>
#include <mechanics/physics/laws.hpp>
#include <cmath>
#include <stdexcept>

namespace mechanics {
namespace {
void require(bool p,const char* message) { if(!p) throw std::invalid_argument(message); }
bool positive(double x) { return x>0&&std::isfinite(x); }
}
void validate_model(const PhysicalModel& m) {
    require(math::finite(m.gravity.acceleration),"nonfinite gravity");
    for(const auto& b:m.rigid_bodies) {
        require(positive(b.mass),"mass must be positive");
        const auto I=b.principal_inertia;
        require(positive(I.x)&&positive(I.y)&&positive(I.z),"inertia must be positive");
        require(I.x<=I.y+I.z&&I.y<=I.x+I.z&&I.z<=I.x+I.y,"unphysical principal inertia");
    }
    for(const auto& b:m.rotating_bodies) require(positive(b.inertia),"rotary inertia must be positive");
    const auto valid=[&](BodyId id) { return id<m.rotating_bodies.size(); };
    for(const auto& s:m.springs) {
        require(valid(s.body)&&(!s.reference||valid(*s.reference)),"invalid spring attachment");
        require(!s.reference||*s.reference!=s.body,"self attached spring");
        require(s.stiffness>=0&&std::isfinite(s.stiffness)&&std::isfinite(s.rest_angle),"invalid spring");
    }
    for(const auto& b:m.bearings) require(valid(b.body)&&b.coefficient>=0&&std::isfinite(b.coefficient),"invalid bearing");
    for(const auto& g:m.gear_meshes) {
        require(valid(g.first)&&valid(g.second)&&g.first!=g.second,"invalid gear attachment");
        require(!g.carrier||(valid(*g.carrier)&&*g.carrier!=g.first&&*g.carrier!=g.second),"invalid carrier");
        require(positive(g.first_radius)&&positive(g.second_radius)&&std::isfinite(g.rolling_constant),"invalid gear geometry");
    }
    for(const auto& c:m.angular_stops) {
        require(valid(c.body)&&std::isfinite(c.lower)&&std::isfinite(c.upper)&&c.lower<c.upper,"invalid angular stop");
        require(c.restitution>=0&&c.restitution<=1&&std::isfinite(c.restitution),"invalid restitution");
    }
    for(const auto& p:m.pin_and_slots) {
        require(valid(p.pin)&&valid(p.slot)&&p.pin!=p.slot,"invalid pin-and-slot attachment");
        require(!p.carrier||(valid(*p.carrier)&&*p.carrier!=p.pin&&*p.carrier!=p.slot),"invalid pin-and-slot carrier");
        require(positive(p.pin_radius)&&p.centre_distance>=0&&std::isfinite(p.centre_distance)
            &&p.centre_distance<p.pin_radius&&std::isfinite(p.offset_direction),"invalid pin-and-slot geometry");
    }
}
void validate_state(const PhysicalModel& m,const PhysicalState& s) {
    require(std::isfinite(s.time),"nonfinite time");
    require(s.rigid_bodies.size()==m.rigid_bodies.size()&&s.rotating_bodies.size()==m.rotating_bodies.size(),"state/model dimensions");
    for(const auto& b:s.rigid_bodies) {
        require(math::finite(b.position)&&math::finite(b.linear_momentum)&&math::finite(b.angular_momentum),"nonfinite rigid state");
        require(std::isfinite(b.orientation.squared_norm())&&std::abs(b.orientation.squared_norm()-1)<1e-9,"orientation must be unit quaternion");
    }
    for(const auto& b:s.rotating_bodies) require(std::isfinite(b.angle)&&std::isfinite(b.angular_momentum),"nonfinite rotary state");
    for(const auto& c:m.angular_stops) require(s.rotating_bodies[c.body].angle>=c.lower-1e-10&&s.rotating_bodies[c.body].angle<=c.upper+1e-10,"state penetrates angular stop");
}
double angular_velocity(const RotatingBody& b,const RotatingBodyState& s) { return s.angular_momentum/b.inertia; }
Vec3 angular_velocity(const RigidBody& b,const RigidBodyState& s) {
    auto local=s.orientation.conjugate().rotate(s.angular_momentum);
    auto I=b.principal_inertia;
    return s.orientation.rotate({local.x/I.x,local.y/I.y,local.z/I.z});
}
double kinetic_energy(const PhysicalModel& m,const PhysicalState& s) {
    double E=0;
    for(std::size_t i=0;i<m.rotating_bodies.size();++i) {
        auto p=s.rotating_bodies[i].angular_momentum;
        E+=0.5*p*p/m.rotating_bodies[i].inertia;
    }
    for(std::size_t i=0;i<m.rigid_bodies.size();++i) {
        const auto& b=s.rigid_bodies[i];
        E+=0.5*math::dot(b.linear_momentum,b.linear_momentum)/m.rigid_bodies[i].mass;
        E+=0.5*math::dot(b.angular_momentum,angular_velocity(m.rigid_bodies[i],b));
    }
    return E;
}
double potential_energy(const PhysicalModel& m,const PhysicalState& s) {
    double E=0;
    for(std::size_t i=0;i<m.rigid_bodies.size();++i)
        E-=m.rigid_bodies[i].mass*math::dot(m.gravity.acceleration,s.rigid_bodies[i].position);
    for(const auto& spring:m.springs) {
        double x=spring_deformation(spring,s);
        E+=0.5*spring.stiffness*x*x;
    }
    return E;
}
double total_energy(const PhysicalModel& m,const PhysicalState& s) { return kinetic_energy(m,s)+potential_energy(m,s); }
Vec3 linear_momentum(const PhysicalState& s) { Vec3 p; for(const auto& b:s.rigid_bodies) p+=b.linear_momentum; return p; }
Vec3 angular_momentum(const PhysicalState& s) {
    Vec3 L;
    for(const auto& b:s.rigid_bodies) L+=b.angular_momentum+math::cross(b.position,b.linear_momentum);
    return L;
}
}
