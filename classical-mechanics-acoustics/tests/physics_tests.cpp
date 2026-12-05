#include <mechanics/mechanisms/gears.hpp>
#include <mechanics/mechanisms/astronomy.hpp>
#include <mechanics/numerics/evolution.hpp>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace mechanics;
namespace {
void near(double a,double b,double tolerance,const char* label) {
    if(!std::isfinite(a)||std::abs(a-b)>tolerance) throw std::runtime_error(std::string(label)+": "+std::to_string(a)+" vs "+std::to_string(b));
}
void check(bool b,const char* label) { if(!b) throw std::runtime_error(label); }
template<class F> void rejects(F f) { bool threw=false; try {f();} catch(const std::exception&) {threw=true;} check(threw,"expected explicit failure"); }
PhysicalModel rotor() { PhysicalModel m; m.rotating_bodies={{"rotor",1}}; return m; }
PhysicalState state(double angle=0,double momentum=0) { PhysicalState s; s.rotating_bodies={{angle,momentum}}; return s; }
double oscillator_error(double h) {
    auto m=rotor(); m.springs={{0,{},4,0}};
    EvolutionOptions o; o.max_step=h;
    auto s=evolve_step(m,state(1),1,{},VelocityVerlet{},o).state;
    return std::hypot(s.rotating_bodies[0].angle-std::cos(2),s.rotating_bodies[0].angular_momentum+2*std::sin(2));
}
}
int main() {
    int failures=0;
    auto test=[&](const char* name,std::function<void()> f) {
        try { f(); std::cout<<"PASS "<<name<<'\n'; }
        catch(const std::exception& e) { ++failures; std::cerr<<"FAIL "<<name<<": "<<e.what()<<'\n'; }
    };
    test("constant torque analytic solution and state immutability",[] {
        auto m=rotor(); auto s=state(.2,.4);
        auto r=evolve_step(m,s,2,{{},{},{.3}});
        near(r.state.rotating_bodies[0].angle,.2+.4*2+.5*.3*4,1e-12,"angle");
        near(r.state.rotating_bodies[0].angular_momentum,1,1e-12,"momentum");
        near(r.state.time,2,0,"time"); near(s.rotating_bodies[0].angle,.2,0,"input unchanged");
    });
    test("ballistic rigid body and gravitational energy",[] {
        PhysicalModel m; m.rigid_bodies={{"body",2,{1,1,1}}}; m.gravity.acceleration={0,-9.81,0};
        PhysicalState s; s.rigid_bodies={{{0,10,0},{},{2,0,0},{}}};
        auto r=evolve_step(m,s,1).state;
        near(r.rigid_bodies[0].position.x,1,1e-12,"x");
        near(r.rigid_bodies[0].position.y,10-9.81/2,1e-11,"y");
        near(total_energy(m,r),total_energy(m,s),1e-10,"energy");
    });
    test("anisotropic free rigid body momentum and rotation",[] {
        PhysicalModel m; m.rigid_bodies={{"top",1,{2,3,4}}};
        PhysicalState s; s.rigid_bodies={{{},{},{},{1,2,3}}};
        auto r=evolve_step(m,s,10).state;
        near(math::norm(r.rigid_bodies[0].angular_momentum-s.rigid_bodies[0].angular_momentum),0,0,"angular momentum");
        near(r.rigid_bodies[0].orientation.squared_norm(),1,1e-12,"unit orientation");
        near(total_energy(m,r),total_energy(m,s),1e-5,"bounded rotational energy error");
        check(std::abs(r.rigid_bodies[0].orientation.w-1)>.01,"rotation evolved");
    });
    test("Verlet second order convergence",[] { check(oscillator_error(.02)/oscillator_error(.01)>3.8,"second order error ratio"); });
    test("long oscillator run bounded energy",[] {
        auto m=rotor(); m.springs={{0,{},4,0}}; auto s=state(1); double E=total_energy(m,s),error=0;
        for(int i=0;i<2000;++i) { s=evolve_step(m,s,.05).state; error=std::max(error,std::abs(total_energy(m,s)-E)); }
        check(error<4e-5,"oscillator energy bound");
    });
    test("symplectic Euler oscillator bounded energy",[] {
        auto m=rotor(); m.springs={{0,{},4,0}}; auto s=state(1); double error=0;
        for(int i=0;i<2000;++i) { s=evolve_step(m,s,.05,{},SymplecticEuler{}).state; error=std::max(error,std::abs(total_energy(m,s)-2)); }
        check(error<.02,"symplectic Euler energy bound");
    });
    test("gear train analytic ratio and reflected inertia",[] {
        auto t=demonstration_train(); auto s=t.initial_state;
        double I=t.model.rotating_bodies[0].inertia+.25*t.model.rotating_bodies[1].inertia+t.model.rotating_bodies[2].inertia/36;
        double torque=.0002,dt=2;
        auto r=evolve_step(t.model,s,dt,{{},{},{torque,0,0}});
        const auto& b=r.state.rotating_bodies;
        near(b[0].angle,2*dt+.5*torque/I*dt*dt,1e-10,"reflected inertia");
        near(b[1].angle,-b[0].angle/2,1e-12,"first ratio");
        near(b[2].angle,b[0].angle/6,1e-12,"second ratio");
        near(r.diagnostics.constraint_residual,0,1e-12,"constraint residual");
    });
    test("ideal gears conserve energy without input",[] {
        auto t=demonstration_train(); auto s=evolve_step(t.model,t.initial_state,20).state;
        near(total_energy(t.model,s),total_energy(t.model,t.initial_state),1e-14,"gear energy");
    });
    test("carrier gearing conserves total angular momentum",[] {
        PhysicalModel m; m.rotating_bodies={{"sun",1},{"planet",2},{"carrier",3}};
        m.gear_meshes={{0,1,2,1,2,0}};
        PhysicalState s; s.rotating_bodies={{0,1},{0,1},{0,2}};
        auto r=evolve_step(m,s,1).state;
        double L=0; for(auto b:r.rotating_bodies) L+=b.angular_momentum;
        near(L,4,1e-12,"total momentum");
    });
    test("viscous bearing exact free decay",[] {
        auto m=rotor(); m.bearings={{0,.3}};
        auto s=evolve_step(m,state(0,2),3).state;
        near(s.rotating_bodies[0].angular_momentum,2*std::exp(-.9),1e-12,"decay");
    });
    test("impact time restitution and energy loss",[] {
        auto m=rotor(); m.angular_stops={{0,-1,1,.5}};
        EvolutionOptions o; o.max_step=.5;
        auto r=evolve_step(m,state(0,4),.5,{},VelocityVerlet{},o);
        near(r.state.rotating_bodies[0].angle,.5,1e-12,"remaining travel after impact");
        near(r.state.rotating_bodies[0].angular_momentum,-2,1e-12,"restitution");
        near(r.diagnostics.contact_energy_loss,6,1e-12,"impact energy loss");
        check(r.diagnostics.impacts==1,"one impact");
    });
    test("multiple impacts cannot tunnel through angular stops",[] {
        auto m=rotor(); m.angular_stops={{0,-1,1,1}}; EvolutionOptions o; o.max_step=2;
        auto r=evolve_step(m,state(0,10),2,{},VelocityVerlet{},o);
        near(r.state.rotating_bodies[0].angle,0,1e-11,"multiple reflection position");
        near(kinetic_energy(m,r.state),50,1e-11,"elastic energy");
        check(r.diagnostics.impacts==10,"ten impacts");
    });
    test("gear connected contact transmits impulse",[] {
        PhysicalModel m; m.rotating_bodies={{"a",1},{"b",1}};
        m.gear_meshes={{0,1,{},1,1,0}}; m.angular_stops={{0,-1,1,.5}};
        PhysicalState s; s.rotating_bodies={{0,4},{0,-4}}; EvolutionOptions o; o.max_step=.5;
        auto r=evolve_step(m,s,.5,{},VelocityVerlet{},o);
        near(r.state.rotating_bodies[0].angular_momentum,-2,1e-12,"first impulse");
        near(r.state.rotating_bodies[1].angular_momentum,2,1e-12,"transmitted impulse");
        near(r.diagnostics.contact_energy_loss,12,1e-12,"train impact energy");
    });
    test("invalid state and failure contracts",[] {
        auto m=rotor(); auto s=state();
        rejects([&]{evolve_step(m,s,-1);});
        rejects([&]{evolve_step(m,s,1,{{},{},{1,2}});});
        rejects([&]{evolve_step(m,s,1,{{},{},{std::numeric_limits<double>::quiet_NaN()}});});
        auto bad=m; bad.rotating_bodies[0].inertia=0; rejects([&]{evolve_step(bad,s,1);});
        auto t=demonstration_train(); t.initial_state.rotating_bodies[1].angle=1;
        rejects([&]{evolve_step(t.model,t.initial_state,1);});
        EvolutionOptions o; o.max_substeps=1; rejects([&]{evolve_step(m,s,1,{},VelocityVerlet{},o);});
        near(s.time,0,0,"failure leaves input unchanged");
        near(evolve_step(m,s,0).state.time,0,0,"zero evolution identity");
        auto huge_time=s; huge_time.time=1e308; rejects([&]{evolve_step(m,huge_time,1);});
        auto gears=demonstration_train(); gears.initial_state.rotating_bodies[0].angular_momentum=1;
        rejects([&]{evolve_step(gears.model,gears.initial_state,1);});
    });
    test("redundant constraint systems report failure",[] {
        auto t=demonstration_train(); t.model.gear_meshes.push_back(t.model.gear_meshes[0]);
        rejects([&]{evolve_step(t.model,t.initial_state,1);});
    });
    test("coupled spring action and reaction",[] {
        PhysicalModel m; m.rotating_bodies={{"a",1},{"b",2}};
        m.springs={{0,1,4,0}};
        PhysicalState s; s.rotating_bodies={{1,0},{0,0}};
        auto r=evolve_step(m,s,5).state;
        near(r.rotating_bodies[0].angular_momentum+r.rotating_bodies[1].angular_momentum,0,1e-12,"internal torque balance");
        near(total_energy(m,r),total_energy(m,s),6e-5,"spring energy");
    });
    test("pin-and-slot geometry, energy and unwrapped revolutions",[] {
        PhysicalModel m;m.rotating_bodies={{"pin",1},{"slot",2}};
        m.pin_and_slots={{0,1,{},1,.11,0}};
        PhysicalState s;s.rotating_bodies={{0,1},{0,2/.89}};
        const auto before=s;double E=kinetic_energy(m,s),max_error=0;
        EvolutionOptions o;o.max_step=.01;
        for(int i=0;i<1000;++i) {
            auto r=evolve_step(m,s,.1,{},VelocityVerlet{},o);s=r.state;
            double pin=s.rotating_bodies[0].angle,slot=s.rotating_bodies[1].angle;
            // Independent Cartesian geometry: pin lies on the slot centreline.
            near((std::cos(pin)-.11)*std::sin(slot)-std::sin(pin)*std::cos(slot),0,2e-11,"pin on radial slot");
            max_error=std::max(max_error,std::abs(kinetic_energy(m,s)-E)/E);
        }
        check(max_error<2e-6,"bounded pin-and-slot energy error");
        check(s.rotating_bodies[0].angle>100,"continuous unwrapped rotations");
        near(before.rotating_bodies[0].angle,0,0,"initial state immutable");
        auto bad=m;bad.pin_and_slots[0].centre_distance=1;rejects([&]{validate_model(bad);});
        auto stopped=m;stopped.angular_stops={{0,-1,1,.5}};
        rejects([&]{evolve_step(stopped,before,.1);});
    });
    test("nonlinear RATTLE second order convergence",[] {
        PhysicalModel m;m.rotating_bodies={{"pin",1},{"slot",2}};
        m.pin_and_slots={{0,1,{},1,.11,0}};
        PhysicalState s;s.rotating_bodies={{0,1},{0,2/.89}};
        auto run=[&](double h) {EvolutionOptions o;o.max_step=h;return evolve_step(m,s,2,{},VelocityVerlet{},o).state;};
        auto reference=run(.0005);
        auto error=[&](double h) {auto q=run(h);return std::abs(q.rotating_bodies[0].angle-reference.rotating_bodies[0].angle);};
        check(error(.02)/error(.01)>3.8,"nonlinear second order error ratio");
    });
    test("complete Antikythera train, carrier and astronomical ratios",[] {
        Antikythera t;check(t.gears.size()==35&&t.model.rotating_bodies.size()==20,"full reference model");
        PhysicalInputs u;u.rotating_torques.resize(20);u.rotating_torques[t.drive]=-.00001;
        auto s=evolve_step(t.model,t.initial_state,10,u).state;
        double sun=s.rotating_bodies[0].angle;
        check(sun>1,"physical torque advances calendar from rest");
        near(s.rotating_bodies[12].angle/sun,-5./19,2e-10,"Metonic 5 turns per 19 years");
        near(s.rotating_bodies[13].angle/sun,1./4,2e-10,"Games 4 years");
        near(s.rotating_bodies[15].angle/sun,-1./76,2e-10,"Callippic 76 years");
        double saros=-4*(235./19)/223;
        near(s.rotating_bodies[17].angle/sun,saros,2e-10,"Saros 223 synodic months");
        near(s.rotating_bodies[19].angle/sun,saros/12,2e-10,"Exeligmos three Saros cycles");
        const auto& p=t.model.pin_and_slots[0];
        double carrier=s.rotating_bodies[*p.carrier].angle;
        double pin=s.rotating_bodies[p.pin].angle-carrier,slot=s.rotating_bodies[p.slot].angle-carrier;
        near((p.pin_radius*std::cos(pin)-p.centre_distance)*std::sin(slot)-p.pin_radius*std::sin(pin)*std::cos(slot),0,2e-11,"carried pin geometry");
        // Removing the eccentricity recovers 254 sidereal lunar turns in 19 years.
        t.model.pin_and_slots[0].centre_distance=0;
        auto circular=evolve_step(t.model,t.initial_state,3,u).state;
        near(circular.rotating_bodies[9].angle/circular.rotating_bodies[0].angle,254./19,2e-9,"mean lunar ratio");
        auto coast=evolve_step(t.model,circular,20).state;
        near(kinetic_energy(t.model,coast),kinetic_energy(t.model,circular),2e-15,"linear full-train energy");
    });
    test("astronomical observations, phase geometry and calendar wrapping",[] {
        Antikythera t;auto s=t.initial_state;
        auto phase=[&](double turn) {s.rotating_bodies[9].angle=turn*2*std::acos(-1);return read_astronomy(t,s);};
        auto new_moon=phase(0);near(new_moon.illuminated_fraction,0,1e-15,"new Moon dark");
        check(new_moon.phase==LunarPhase::New,"new phase name");
        auto quarter=phase(.25);near(quarter.illuminated_fraction,.5,1e-15,"first quarter illumination");
        check(quarter.phase==LunarPhase::FirstQuarter,"first quarter name");
        auto full=phase(.5);near(full.illuminated_fraction,1,1e-15,"full Moon lit");
        check(full.phase==LunarPhase::Full,"full phase name");
        auto last=phase(.75);check(last.phase==LunarPhase::LastQuarter,"last quarter name");
        auto wrapped=phase(-.25);near(wrapped.phase_turn,.75,1e-15,"negative phase wraps");
        check(wrapped.phase==LunarPhase::LastQuarter,"negative last quarter");
        // A white crescent's projected area must agree with the illuminated
        // fraction; the terminator lies at cos(elongation)*the disc edge.
        auto crescent=phase(.05);check(crescent.illuminated_fraction<.03,"thin crescent");
        s.rotating_bodies[0].angle=(362.5/365)*2*std::acos(-1);
        auto egypt=read_astronomy(t,s);check(egypt.egyptian_month==12&&egypt.egyptian_day==3,"five added Egyptian days");
        s.rotating_bodies[0].angle=-.1*2*std::acos(-1);
        auto backwards=read_astronomy(t,s);near(backwards.solar_longitude,324,1e-12,"negative solar longitude");
        near(backwards.calendar_days,-36.52422,1e-10,"signed calendar days");
        check(!backwards.lunar_speed_departure,"rest has no measured speed departure");
        s.rotating_bodies[0].angular_momentum=t.model.rotating_bodies[0].inertia;
        s.rotating_bodies[9].angular_momentum=t.model.rotating_bodies[9].inertia*(254./19);
        near(*read_astronomy(t,s).lunar_speed_departure,0,1e-14,"mean lunar speed");
        auto before=s;read_astronomy(t,s);
        near(s.rotating_bodies[0].angle,before.rotating_bodies[0].angle,0,"observation never alters state");
    });
    std::cout<<"Failures: "<<failures<<'\n';
    return failures?1:0;
}
