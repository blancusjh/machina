#include <mechanics/numerics/scene_sound.hpp>
#include <mechanics/numerics/evolution.hpp>
#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <numbers>
#include <stdexcept>

using namespace mechanics;
namespace el=mechanics::elastic;
namespace num=mechanics::numerics;
namespace {
void check(bool p,const char* message) {if(!p) throw std::runtime_error(message);}
void near(double a,double b,double tolerance,const char* message) {check(std::isfinite(a)&&std::abs(a-b)<=tolerance,message);}
el::GearSoundState rest(const el::GearSoundModel& m) {
    return {0,std::vector<el::LocalMeshState>(m.meshes.size()),std::vector<double>(m.cover_modes.size()),std::vector<double>(m.cover_modes.size())};
}
}
int main() {
    int failures=0;
    auto test=[&](const char* label,std::function<void()> function) {
        try {function();std::cout<<"PASS "<<label<<'\n';}catch(const std::exception& e){++failures;std::cerr<<"FAIL "<<label<<": "<<e.what()<<'\n';}
    };
    Antikythera train;el::GearSceneSound model(train);model.cover_modes=num::analyse_modes(model.cover);
    test("rigid solver mesh impulses satisfy angular impulse balance",[] {
        auto t=demonstration_train();PhysicalInputs input;input.rotating_torques={.001,0,0};double dt=.07;
        auto result=evolve_step(t.model,t.initial_state,dt,input);
        for(std::size_t b=0;b<t.model.rotating_bodies.size();++b) {
            double change=input.rotating_torques[b]*dt;
            for(std::size_t i=0;i<t.model.gear_meshes.size();++i) {
                const auto& g=t.model.gear_meshes[i];double radius=0;
                if(g.first==b) radius+=g.first_radius;if(g.second==b) radius+=g.second_radius;
                if(g.carrier&&*g.carrier==b) radius-=g.first_radius+g.second_radius;
                change+=radius*result.diagnostics.gear_impulses[i];
            }
            near(result.state.rotating_bodies[b].angular_momentum-t.initial_state.rotating_bodies[b].angular_momentum,change,2e-17,"net angular impulse");
        }
    });
    test("tooth beams and geometry give periodic one/two pair stiffness",[&] {
        el::validate_model(model);check(model.meshes.size()==18,"complete mechanism meshes");
        for(const auto& mesh:model.meshes) {
            double k=1/(1/el::tooth_stiffness(mesh.first_tooth)+1/el::tooth_stiffness(mesh.second_tooth));
            near(el::mesh_stiffness(mesh,mesh.contact_ratio/2)/k,1,1e-12,"single tooth pair");
            near(el::mesh_stiffness(mesh,(mesh.contact_ratio-1)/2)/k,2,1e-12,"double tooth pair");
            near(el::mesh_stiffness(mesh,.4217)/el::mesh_stiffness(mesh,-9.5783),1,1e-12,"reversal-compatible periodic geometry");
        }
        auto beam=model.meshes[0].first_tooth;double before=el::tooth_stiffness(beam);beam.length*=2;
        near(el::tooth_stiffness(beam)/before,.125,1e-14,"cantilever length scaling");
    });
    test("rectangular cover frequencies, mass and simply supported boundary",[&] {
        const auto& p=model.cover;const auto& mode=model.cover_modes.front();
        double expected=std::numbers::pi/2*std::sqrt(el::bending_rigidity(p)/(p.material.density*p.thickness))*(1/(p.width*p.width)+1/(p.height*p.height));
        near(mode.angular_frequency/(2*std::numbers::pi),expected,1e-12,"analytic plate frequency");
        near(mode.modal_mass,p.material.density*p.thickness*p.width*p.height/4,1e-14,"analytic modal mass");
        near(el::cover_mode_shape(p,mode,{p.width/2,0,0}),0,1e-14,"edge displacement");
        auto bigger=p;bigger.width*=2;bigger.height*=2;
        near(num::analyse_modes(bigger).front().angular_frequency/mode.angular_frequency,.25,1e-14,"cover length scaling");
    });
    test("audible tooth phase follows tooth orientation and the contact direction",[&] {
        const auto& mesh=model.meshes[1];const auto& first=train.gears[2];const auto& second=train.gears[3];
        check(first.name=="b2"&&second.name=="c1","physical reference gears");
        double line=std::atan2(second.centre.y-first.centre.y,second.centre.x-first.centre.x);
        double expected=first.teeth*(first.tooth_orientation-line)/(2*std::numbers::pi);
        near(el::tooth_phase(mesh,train.initial_state),expected,1e-14,"contact phase must use the physical contact direction");
        check(std::abs(std::remainder(mesh.phase_origin-model.meshes[7].phase_origin,1))>.01,
            "two contacts on b2 were incorrectly synchronized");
        auto state=train.initial_state;const auto& carried=model.meshes[4];
        double before=el::tooth_phase(carried,state);state.rotating_bodies[carried.rolling.first].angle=.3;
        state.rotating_bodies[*carried.rolling.carrier].angle=.3;
        near(el::tooth_phase(carried,state),before,1e-14,"carrier rotation must cancel in relative tooth phase");
    });
    test("unloaded motion produces no sound and input state remains immutable",[&] {
        num::SceneSoundEvolution integrator;auto rigid=train.initial_state,to=rigid;to.time=1./240;
        auto sound=rest(model);std::vector<double> forces(model.meshes.size());
        auto result=integrator.evolve_step(model,sound,rigid,to,forces,forces,200);
        check(std::all_of(result.pressure.begin(),result.pressure.end(),[](double p){return p==0;}),"unexcited mechanism silent");
        near(sound.time,0,0,"unchanged input time");near(result.state.time,to.time,0,"evolved physical time");
    });
    test("stationary mesh in loaded elastic equilibrium cannot invent an impact",[&] {
        for(double phase:{0.,.0045,.0074,.012,.999}) {
            auto fixed=model;fixed.meshes[1].phase_origin=phase;
            auto rigid=train.initial_state,to=rigid;to.time=1./240;
            auto sound=rest(fixed);std::vector<double> forces(fixed.meshes.size());forces[1]=.01;
            const auto& mesh=fixed.meshes[1];
            sound.meshes[1].displacement=forces[1]/(std::cos(mesh.pressure_angle)*el::mesh_stiffness(mesh,phase));
            num::SceneSoundEvolution integrator;
            auto result=integrator.evolve_step(fixed,sound,rigid,to,forces,forces,200);
            double peak=0;for(double p:result.pressure) peak=std::max(peak,std::abs(p));
            near(peak,0,1e-15,"stationary loaded equilibrium emitted a spurious impact");
        }
    });
    test("load excites elasticity with causal radiation and linear scaling",[&] {
        auto rigid=train.initial_state,to=rigid;to.time=1./240;
        auto sound=rest(model);std::vector<double> zero(model.meshes.size()),forces=zero;forces[0]=.01;
        num::SceneSoundEvolution first,second;auto base=first.evolve_step(model,sound,rigid,to,zero,forces,200);
        forces[0]*=2;auto doubled=second.evolve_step(model,sound,rigid,to,zero,forces,200);
        double delay=model.listener.distance/model.air.sound_speed;bool audible=false;
        for(std::size_t i=0;i<base.pressure.size();++i) {
            if((i+1)/48000.<delay) near(base.pressure[i],0,0,"causal sound propagation");
            near(doubled.pressure[i],2*base.pressure[i],1e-18,"linear pressure response");audible|=base.pressure[i]!=0;
        }
        check(audible,"loaded elastic mesh must radiate");
        double e=el::vibrational_energy(model,base.state,to);
        near(el::vibrational_energy(model,doubled.state,to)/e,4,1e-12,"quadratic energy response");
    });
    test("nonlinear train evolves with audio at both directions and all time scales",[&] {
        for(double scale:{.1,1.,3.}) for(double direction:{-1.,1.}) {
            auto rigid=train.initial_state;auto sound=rest(model);num::SceneSoundEvolution integrator;
            PhysicalInputs input;input.rotating_torques.resize(train.model.rotating_bodies.size());input.rotating_torques[train.drive]=direction*.0001;
            std::vector<double> previous(model.meshes.size()),forces=previous;double peak=0;
            for(int step=0;step<30;++step) {
                double dt=scale/240;auto result=evolve_step(train.model,rigid,dt,input);
                for(std::size_t i=0;i<forces.size();++i) forces[i]=result.diagnostics.gear_impulses[i]/dt;
                auto audio=integrator.evolve_step(model,sound,rigid,result.state,previous,forces,200);
                for(double p:audio.pressure) {check(std::isfinite(p),"finite emitted pressure");peak=std::max(peak,std::abs(p));}
                sound=audio.state;rigid=result.state;previous=forces;
            }
            near(sound.time,rigid.time,0,"shared simulation time");check(peak>0,"moving loaded scene must emit sound");
        }
    });
    std::cout<<"Failures: "<<failures<<'\n';return failures?1:0;
}
