#include <mechanics/acoustics/model.hpp>
#include <mechanics/numerics/modal_evolution.hpp>
#include <mechanics/numerics/plate_modes.hpp>
#include <mechanics/presentation/wav.hpp>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace el=mechanics::elastic;namespace num=mechanics::numerics;namespace ac=mechanics::acoustics;
namespace {
void check(bool p,const char* label) {if(!p) throw std::runtime_error(label);}
void near(double a,double b,double tolerance,const char* label) {check(std::isfinite(a)&&std::abs(a-b)<=tolerance,label);}
template<class F> void rejects(F f) {bool rejected=false;try {f();} catch(const std::exception&) {rejected=true;} check(rejected,"invalid input accepted");}
el::VibrationalState rest(const el::VibrationalModel& m) {return {0,std::vector<double>(m.modes.size()),std::vector<double>(m.modes.size())};}
}
int main() {
    int failures=0;
    auto test=[&](const char* label,std::function<void()> f){try {f();std::cout<<"PASS "<<label<<'\n';} catch(const std::exception& e){++failures;std::cerr<<"FAIL "<<label<<": "<<e.what()<<'\n';}};
    auto model=num::analyse_modes(el::ClampedCircularPlate{});
    test("clamped circular plate published frequency parameters and boundary conditions",[&] {
        constexpr double reference[]={10.2158,39.7711,89.1041};
        for(std::size_t i=0;i<3;++i) {
            const auto& mode=model.modes[i];near(mode.wavenumber*mode.wavenumber,reference[i],1e-4,"frequency parameter");
            near(num::mode_shape(mode,0),1,1e-14,"centre normalization");
            near(num::mode_shape(mode,1),0,1e-12,"clamped edge displacement");
            near(num::mode_shape_derivative(mode,1),0,2e-10,"clamped edge slope");
            check(mode.modal_mass>0,"positive modal mass");
        }
    });
    test("modal mass orthogonality independent quadrature",[&] {
        for(int a=0;a<3;++a) for(int b=a+1;b<3;++b) {
            double sum=0;constexpr int n=3000;
            for(int i=0;i<=n;++i) {
                double r=double(i)/n;sum+=(i==0||i==n?1:i%2?4:2)*r*num::mode_shape(model.modes[a],r)*num::mode_shape(model.modes[b],r);
            }
            near(sum/(3*n),0,2e-10,"orthogonal axisymmetric modes");
        }
    });
    test("elastic frequency scaling with Young modulus, density and geometry",[&] {
        auto plate=model.plate;plate.material.young_modulus*=4;
        auto stiffer=num::analyse_modes(plate);near(stiffer.modes[0].angular_frequency/model.modes[0].angular_frequency,2,1e-12,"E scaling");
        plate=model.plate;plate.material.density*=4;auto heavier=num::analyse_modes(plate);
        near(heavier.modes[0].angular_frequency/model.modes[0].angular_frequency,.5,1e-12,"density scaling");
        near(heavier.modes[0].modal_mass/model.modes[0].modal_mass,4,1e-12,"modal mass scaling");
        plate=model.plate;plate.radius*=2;near(num::analyse_modes(plate).modes[0].angular_frequency/model.modes[0].angular_frequency,.25,1e-12,"radius scaling");
        plate=model.plate;plate.thickness*=2;near(num::analyse_modes(plate).modes[0].angular_frequency/model.modes[0].angular_frequency,2,1e-12,"thickness scaling");
    });
    test("evolve_step analytic displacement, forcing and immutable input",[&] {
        auto m=model;for(auto& mode:m.modes) mode.damping_ratio=0;
        auto s=rest(m);s.displacements[0]=1e-6;
        double dt=.0171,w=m.modes[0].angular_frequency,F=1e-5,equilibrium=F/(m.modes[0].modal_mass*w*w);
        auto q=num::evolve_step(m,s,dt,{F,0,0});
        near(q.displacements[0],equilibrium+(1e-6-equilibrium)*std::cos(w*dt),1e-18,"forced analytic displacement");
        near(q.momenta[0],-m.modes[0].modal_mass*w*(1e-6-equilibrium)*std::sin(w*dt),1e-17,"forced analytic momentum");
        near(s.displacements[0],1e-6,0,"input state unchanged");near(q.time,dt,0,"timestamp");
        near(num::evolve_step(m,s,0).displacements[0],s.displacements[0],0,"zero step unchanged");
    });
    test("free-mode energy conservation and strictly dissipative damping",[&] {
        auto m=model;for(auto& mode:m.modes) mode.damping_ratio=0;
        auto s=rest(m);s.momenta={1e-6,2e-6,3e-6};double energy=el::total_energy(m,s);
        for(int i=0;i<12000;++i) s=num::evolve_step(m,s,1./48000);
        near(el::total_energy(m,s)/energy,1,2e-11,"energy conservation");
        m=model;s=rest(m);s.momenta={1e-6,2e-6,3e-6};double initial=el::total_energy(m,s),previous=initial;
        for(int i=0;i<12000;++i) {s=num::evolve_step(m,s,1./48000);double next=el::total_energy(m,s);check(next<=previous*(1+1e-12),"damping created energy");previous=next;}
        check(previous<initial*.5,"damping must dissipate energy");
    });
    test("constant force relaxes to elastic equilibrium",[&] {
        auto q=num::evolve_step(model,rest(model),100,{1e-5,0,0});
        const auto& mode=model.modes[0];near(q.displacements[0],1e-5/(mode.modal_mass*mode.angular_frequency*mode.angular_frequency),1e-20,"static equilibrium");
        near(q.momenta[0],0,1e-20,"relaxed momentum");
    });
    test("half-sine force pulse has specified physical impulse",[] {
        el::NormalForcePulse p;double sum=0;constexpr int n=2000;
        for(int i=0;i<=n;++i) sum+=(i==0||i==n?1:i%2?4:2)*el::pulse_force(p,p.start+p.duration*i/n);
        near(sum*p.duration/(3*n),p.impulse,1e-16,"pulse integral");
        near(el::pulse_force(p,0),0,0,"force before pulse");near(el::pulse_force(p,1),0,0,"force after pulse");
    });
    test("silence without excitation, pressure linearity and acoustic delay",[&] {
        ac::BaffledPlateRadiation a;auto s=rest(model);
        near(ac::radiated_pressure(a,model,num::evolve_step(model,s,1)),0,0,"unexcited body silent");
        s.displacements[0]=1e-6;double pressure=ac::radiated_pressure(a,model,s);
        auto farther=a;farther.listener.distance*=2;
        near(ac::radiated_pressure(farther,model,s),pressure/2,1e-15,"inverse distance radiation");
        near(ac::propagation_delay(farther),2*ac::propagation_delay(a),1e-16,"sound propagation delay");
        s.displacements[0]*=2;near(ac::radiated_pressure(a,model,s),2*pressure,1e-15,"linear pressure");
    });
    test("explicit failure contracts",[&] {
        auto s=rest(model);rejects([&]{num::evolve_step(model,s,-1);});rejects([&]{num::evolve_step(model,s,.1,{1});});
        rejects([&]{num::evolve_step(model,s,.1,{0,0,std::numeric_limits<double>::quiet_NaN()});});
        auto bad=model.plate;bad.material.poisson_ratio=.5;rejects([&]{num::analyse_modes(bad);});
        rejects([&]{num::analyse_modes(model.plate,4);});auto near_listener=ac::BaffledPlateRadiation{};near_listener.listener.distance=.01;
        rejects([&]{ac::radiated_pressure(near_listener,model,s);});near(s.time,0,0,"failed call did not advance state");
    });
    test("WAV PCM header, explicit gain and clipping rejection",[] {
        auto path=std::filesystem::temp_directory_path()/"mechanics-acoustic-verification.wav";
        mechanics::presentation::write_wav(path,{0,.001,-.001},48000,100);
        std::ifstream f(path,std::ios::binary);std::vector<unsigned char> bytes{std::istreambuf_iterator<char>(f),{}};
        check(bytes.size()==50,"WAV size");check(std::string(bytes.begin(),bytes.begin()+4)=="RIFF","RIFF header");
        check(bytes[22]==1&&bytes[34]==16,"mono PCM16");check(bytes[24]==128&&bytes[25]==187,"48000 Hz");
        auto sample=static_cast<std::int16_t>(unsigned(bytes[46])|(unsigned(bytes[47])<<8));near(sample,3277,0,"fixed playback gain");
        rejects([&]{mechanics::presentation::write_wav(path,{.1},48000,100);});
        std::filesystem::remove(path);
    });
    std::cout<<"Failures: "<<failures<<'\n';return failures?1:0;
}
