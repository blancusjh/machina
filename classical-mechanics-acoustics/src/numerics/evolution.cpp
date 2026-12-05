#include <mechanics/numerics/evolution.hpp>
#include <mechanics/physics/laws.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace mechanics {
namespace {
using Row = std::vector<double>;
struct Formulation {
    const PhysicalModel& model;
    std::vector<Row> J;
    explicit Formulation(const PhysicalModel& m):model(m) {}
    // Constraint coordinates and their derivatives live only in this numerical
    // formulation. PinAndSlot itself contains just physical geometry.
    std::vector<double> update(const PhysicalState& s) {
        J.clear(); std::vector<double> c;
        for(const auto& g:model.gear_meshes) {
            Row r(model.rotating_bodies.size());
            r[g.first]+=g.first_radius; r[g.second]+=g.second_radius;
            if(g.carrier) r[*g.carrier]-=g.first_radius+g.second_radius;
            double value=-g.rolling_constant;
            for(std::size_t k=0;k<r.size();++k) value+=r[k]*s.rotating_bodies[k].angle;
            c.push_back(value); J.push_back(std::move(r));
        }
        for(const auto& p:model.pin_and_slots) {
            double carrier=p.carrier?s.rotating_bodies[*p.carrier].angle:0;
            double pin=s.rotating_bodies[p.pin].angle-carrier;
            double slot=s.rotating_bodies[p.slot].angle-carrier;
            double phi=pin-p.offset_direction,k=p.centre_distance/p.pin_radius;
            // Unwrapped angle; the bounded eccentric correction is periodic.
            double correction=std::atan2(k*std::sin(phi),1-k*std::cos(phi));
            double derivative=(1-k*std::cos(phi))/(1-2*k*std::cos(phi)+k*k);
            Row r(model.rotating_bodies.size());
            r[p.pin]=-p.pin_radius*derivative; r[p.slot]=p.pin_radius;
            if(p.carrier) r[*p.carrier]=p.pin_radius*(derivative-1);
            c.push_back(p.pin_radius*(slot-pin-correction)); J.push_back(std::move(r));
        }
        return c;
    }
    double row_velocity(const Row& r,const PhysicalState& s) const {
        double v=0;
        for(std::size_t i=0;i<r.size();++i) v+=r[i]*angular_velocity(model.rotating_bodies[i],s.rotating_bodies[i]);
        return v;
    }
    std::vector<double> impulses(const std::vector<Row>& rows,const std::vector<double>& rhs) const {
        math::DenseMatrix A(rows.size(),rows.size());
        for(std::size_t i=0;i<rows.size();++i) for(std::size_t j=0;j<rows.size();++j)
            for(std::size_t k=0;k<model.rotating_bodies.size();++k)
                A(i,j)+=rows[i][k]*rows[j][k]/model.rotating_bodies[k].inertia;
        return math::solve_linear_system(std::move(A),rhs);
    }
    void project_momentum(PhysicalState& s,std::vector<double>* mesh_impulses=nullptr) const {
        if(J.empty()) return;
        std::vector<double> rhs; for(const auto& r:J) rhs.push_back(-row_velocity(r,s));
        auto lambda=impulses(J,rhs);
        if(mesh_impulses) for(std::size_t i=0;i<mesh_impulses->size();++i) (*mesh_impulses)[i]+=lambda[i];
        for(std::size_t i=0;i<J.size();++i) for(std::size_t k=0;k<J[i].size();++k)
            s.rotating_bodies[k].angular_momentum+=J[i][k]*lambda[i];
    }
    double residual(const PhysicalState& s) {
        double error=0;
        for(double c:update(s)) error=std::max(error,std::abs(c));
        return error;
    }
    // SHAKE/RATTLE position correction along the STARTING normals. Updating
    // the normals used for the correction would introduce artificial damping.
    void project_position(PhysicalState& s,const std::vector<Row>& start_rows,
                          double h,const EvolutionOptions& o,std::vector<double>* mesh_impulses=nullptr) {
        if(start_rows.empty()) return;
        for(std::size_t iteration=0;iteration<o.max_projection_iterations;++iteration) {
            auto c=update(s); double error=0;
            for(double v:c) error=std::max(error,std::abs(v));
            if(error<=o.constraint_tolerance*.01) return;
            math::DenseMatrix A(J.size(),J.size());
            for(std::size_t i=0;i<J.size();++i) for(std::size_t j=0;j<J.size();++j)
                for(std::size_t k=0;k<model.rotating_bodies.size();++k)
                    A(i,j)+=J[i][k]*start_rows[j][k]/model.rotating_bodies[k].inertia;
            for(double& v:c) v=-v;
            auto lambda=math::solve_linear_system(std::move(A),c);
            if(mesh_impulses) for(std::size_t i=0;i<mesh_impulses->size();++i) (*mesh_impulses)[i]+=lambda[i]/h;
            for(std::size_t i=0;i<J.size();++i) for(std::size_t k=0;k<J[i].size();++k) {
                const double impulse=start_rows[i][k]*lambda[i]/h;
                s.rotating_bodies[k].angle+=h*impulse/model.rotating_bodies[k].inertia;
                s.rotating_bodies[k].angular_momentum+=impulse;
            }
        }
        throw std::runtime_error("nonlinear position projection did not converge");
    }

};

void kick(const PhysicalModel& m,PhysicalState& s,const PhysicalInputs& u,double h) {
    for(std::size_t i=0;i<m.rigid_bodies.size();++i) {
        s.rigid_bodies[i].linear_momentum+=h*(gravitational_force(m.gravity,m.rigid_bodies[i])+(u.forces.empty()?Vec3{}:u.forces[i]));
        s.rigid_bodies[i].angular_momentum+=h*(u.torques.empty()?Vec3{}:u.torques[i]);
    }
    for(std::size_t i=0;i<m.rotating_bodies.size();++i)
        if(!u.rotating_torques.empty()) s.rotating_bodies[i].angular_momentum+=h*u.rotating_torques[i];
    for(const auto& f:m.springs) {
        const double impulse=h*spring_torque(f,s);
        s.rotating_bodies[f.body].angular_momentum+=impulse;
        if(f.reference) s.rotating_bodies[*f.reference].angular_momentum-=impulse;
    }
}
void damping(const PhysicalModel& m,PhysicalState& s,double h) {
    for(const auto& b:m.bearings)
        s.rotating_bodies[b.body].angular_momentum*=std::exp(-h*b.coefficient/m.rotating_bodies[b.body].inertia);
}

// Exact Hamiltonian subflow for rotation around one body principal axis.
// World angular momentum stays constant during free rotational drift.
void rotate_axis(const RigidBody& b,RigidBodyState& s,int axis,double h) {
    Vec3 local=s.orientation.conjugate().rotate(s.angular_momentum),e;
    e[axis]=1;
    s.orientation=(s.orientation*Quaternion::axis_angle(e,h*local[axis]/b.principal_inertia[axis])).normalized();
}
void rigid_drift(const PhysicalModel& m,PhysicalState& s,double h,bool second_order) {
    for(std::size_t i=0;i<m.rigid_bodies.size();++i) {
        auto& b=s.rigid_bodies[i]; const auto& physical=m.rigid_bodies[i];
        b.position+=h*b.linear_momentum/physical.mass;
        if(second_order) {
            rotate_axis(physical,b,0,h/2); rotate_axis(physical,b,1,h/2);
            rotate_axis(physical,b,2,h);
            rotate_axis(physical,b,1,h/2); rotate_axis(physical,b,0,h/2);
        } else for(int k=0;k<3;++k) rotate_axis(physical,b,k,h);
    }
}

struct Contact { Row row; double target{}; };
void resolve_contacts(const PhysicalModel& m,PhysicalState& s,const Formulation& eq,
                      const EvolutionOptions& options,EvolutionDiagnostics& diag) {
    std::vector<Contact> contacts;
    for(const auto& stop:m.angular_stops) {
        const auto& b=s.rotating_bodies[stop.body];
        double w=angular_velocity(m.rotating_bodies[stop.body],b);
        for(int side:{1,-1}) {
            double gap=side==1?b.angle-stop.lower:stop.upper-b.angle;
            if(gap>options.constraint_tolerance) continue;
            Row row(m.rotating_bodies.size()); row[stop.body]=side;
            double vn=side*w;
            contacts.push_back({std::move(row),rebound_speed(stop,vn)});
        }
    }
    if(contacts.empty()) return;
    const PhysicalState before=s;
    std::vector<bool> active(contacts.size());
    for(std::size_t i=0;i<contacts.size();++i) active[i]=eq.row_velocity(contacts[i].row,before)<-1e-12;
    for(std::size_t iteration=0;iteration<options.max_contact_iterations;++iteration) {
        std::vector<Row> rows=eq.J; std::vector<double> rhs;
        for(const auto& r:eq.J) rhs.push_back(-eq.row_velocity(r,before));
        std::vector<std::size_t> indices;
        for(std::size_t i=0;i<contacts.size();++i) if(active[i]) {
            rows.push_back(contacts[i].row);
            rhs.push_back(contacts[i].target-eq.row_velocity(contacts[i].row,before));
            indices.push_back(i);
        }
        auto lambda=eq.impulses(rows,rhs);
        s=before;
        for(std::size_t i=0;i<rows.size();++i) for(std::size_t k=0;k<rows[i].size();++k)
            s.rotating_bodies[k].angular_momentum+=rows[i][k]*lambda[i];
        bool changed=false;
        for(std::size_t k=0;k<indices.size();++k) if(lambda[eq.J.size()+k]<-1e-12) {
            active[indices[k]]=false; changed=true; break;
        }
        if(changed) continue;
        for(std::size_t i=0;i<contacts.size();++i) if(!active[i]&&eq.row_velocity(contacts[i].row,s)<contacts[i].target-1e-12) {
            active[i]=true; changed=true; break;
        }
        if(changed) continue;
        for(std::size_t i=0;i<diag.gear_impulses.size();++i) diag.gear_impulses[i]+=lambda[i];
        diag.impacts+=indices.size();
        diag.contact_energy_loss+=kinetic_energy(m,before)-kinetic_energy(m,s);
        return;
    }
    throw std::runtime_error("contact active set did not converge");
}

void rotary_drift(const PhysicalModel& m,PhysicalState& s,const Formulation& eq,
                  double h,const EvolutionOptions& o,EvolutionDiagnostics& diag) {
    double remaining=h;
    for(std::size_t event=0;remaining>0;++event) {
        if(event>=o.max_contact_iterations) throw std::runtime_error("contact event budget exhausted");
        resolve_contacts(m,s,eq,o,diag);
        double travel=remaining;
        for(const auto& c:m.angular_stops) {
            const auto& b=s.rotating_bodies[c.body];
            double w=angular_velocity(m.rotating_bodies[c.body],b);
            if(std::abs(w)<1e-12) continue;
            double hit=((w>0?c.upper:c.lower)-b.angle)/w;
            if(hit>=0&&hit<travel) travel=hit;
        }
        for(std::size_t i=0;i<m.rotating_bodies.size();++i)
            s.rotating_bodies[i].angle+=travel*angular_velocity(m.rotating_bodies[i],s.rotating_bodies[i]);
        remaining-=travel;
        if(travel==0) throw std::runtime_error("contact drift made no progress");
    }
    resolve_contacts(m,s,eq,o,diag);
}

EvolutionResult evolve(const PhysicalModel& m,const PhysicalState& initial,double dt,
                       const PhysicalInputs& u,bool second_order,const EvolutionOptions& o) {
    validate_model(m); validate_state(m,initial);
    if(!std::isfinite(dt)||dt<0) throw std::invalid_argument("dt must be finite and nonnegative");
    if(!std::isfinite(initial.time+dt)||(dt>0&&initial.time+dt<=initial.time))
        throw std::invalid_argument("requested time increment is not representable");
    if(!(o.max_step>0)||!std::isfinite(o.max_step)||!(o.constraint_tolerance>0)||!std::isfinite(o.constraint_tolerance)||!o.max_substeps||!o.max_contact_iterations||!o.max_projection_iterations)
        throw std::invalid_argument("invalid evolution options");
    if((!u.forces.empty()&&u.forces.size()!=m.rigid_bodies.size())||(!u.torques.empty()&&u.torques.size()!=m.rigid_bodies.size())||(!u.rotating_torques.empty()&&u.rotating_torques.size()!=m.rotating_bodies.size()))
        throw std::invalid_argument("input/model dimensions");
    for(auto v:u.forces) if(!math::finite(v)) throw std::invalid_argument("nonfinite input");
    for(auto v:u.torques) if(!math::finite(v)) throw std::invalid_argument("nonfinite input");
    for(auto v:u.rotating_torques) if(!std::isfinite(v)) throw std::invalid_argument("nonfinite input");
    if(!m.pin_and_slots.empty()&&!m.angular_stops.empty())
        throw std::invalid_argument("nonlinear pin-and-slot with angular impacts is not supported yet");
    Formulation eq(m);
    if(eq.residual(initial)>o.constraint_tolerance) throw std::invalid_argument("initial gear configuration is inadmissible");
    for(const auto& row:eq.J) if(std::abs(eq.row_velocity(row,initial))>o.constraint_tolerance)
        throw std::invalid_argument("initial gear velocities are inadmissible");
    EvolutionResult result{initial,{}};
    result.diagnostics.gear_impulses.resize(m.gear_meshes.size());
    if(dt==0) return result;
    double max_step=o.max_step;
    for(const auto& p:m.pin_and_slots) {
        double rate=angular_velocity(m.rotating_bodies[p.pin],initial.rotating_bodies[p.pin]);
        if(p.carrier) rate-=angular_velocity(m.rotating_bodies[*p.carrier],initial.rotating_bodies[*p.carrier]);
        if(std::abs(rate)>0) max_step=std::min(max_step,.15/std::abs(rate));
    }
    const double count=std::ceil(dt/max_step);
    if(!std::isfinite(count)||count>static_cast<double>(o.max_substeps)) throw std::runtime_error("substep budget exhausted");
    auto n=static_cast<std::size_t>(std::max(1.0,count));
    double h=dt/static_cast<double>(n);
    auto& s=result.state;
    for(std::size_t step=0;step<n;++step) {
        auto* mesh_impulses=&result.diagnostics.gear_impulses;
        damping(m,s,h/2); eq.project_momentum(s,mesh_impulses);
        kick(m,s,u,second_order?h/2:h); eq.project_momentum(s,mesh_impulses);
        const auto start_rows=eq.J;
        rigid_drift(m,s,h,second_order);
        rotary_drift(m,s,eq,h,o,result.diagnostics);
        eq.project_position(s,start_rows,h,o,mesh_impulses);
        eq.project_momentum(s,mesh_impulses);
        if(second_order) { kick(m,s,u,h/2); eq.project_momentum(s,mesh_impulses); }
        damping(m,s,h/2); eq.project_momentum(s,mesh_impulses);
        resolve_contacts(m,s,eq,o,result.diagnostics);
        s.time=initial.time+static_cast<double>(step+1)*h;
        validate_state(m,s);
        result.diagnostics.constraint_residual=std::max(result.diagnostics.constraint_residual,eq.residual(s));
        if(result.diagnostics.constraint_residual>o.constraint_tolerance) throw std::runtime_error("constraint projection failed");
    }
    s.time=initial.time+dt;
    if(!std::isfinite(s.time)) throw std::runtime_error("time overflow");
    result.diagnostics.substeps=n;
    return result;
}
}
EvolutionResult evolve_step(const PhysicalModel& m,const PhysicalState& s,double dt,const PhysicalInputs& u,VelocityVerlet,const EvolutionOptions& o) {
    return evolve(m,s,dt,u,true,o);
}
EvolutionResult evolve_step(const PhysicalModel& m,const PhysicalState& s,double dt,const PhysicalInputs& u,SymplecticEuler,const EvolutionOptions& o) {
    return evolve(m,s,dt,u,false,o);
}
}
