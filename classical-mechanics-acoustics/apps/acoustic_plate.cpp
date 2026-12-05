#include <mechanics/acoustics/model.hpp>
#include <mechanics/numerics/modal_evolution.hpp>
#include <mechanics/numerics/plate_modes.hpp>
#include <mechanics/presentation/wav.hpp>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <string>

namespace {
void usage() {
    std::cout<<"Usage: mechanics_plate_sound [options]\n"
        <<"  --output PATH       WAV (default output/brass-plate.wav)\n"
        <<"  --csv PATH          Optional physical observations at audio rate\n"
        <<"  --material NAME     brass, steel or aluminium (illustrative properties)\n"
        <<"  --radius METRES     Default .040\n  --thickness METRES  Default .0008\n"
        <<"  --loss FACTOR       Default .0006; modal damping ratio = factor/2\n"
        <<"  --impulse N_S       Half-sine pulse integral; default .00001\n"
        <<"  --pulse SECONDS     Pulse duration; default .0005\n"
        <<"  --distance METRES   On-axis listener; default 1\n"
        <<"  --duration SECONDS  Recording; default 4\n"
        <<"  --sample-rate HZ    Default 48000\n  --gain PER_PA       Playback gain; default 100\n"
        <<"  --modes N           1..3 axisymmetric clamped-plate modes\n"
        <<"The force starts at .1 s. This experiment has no tooth contacts.\n";
}
}
int main(int argc,char** argv) {
    namespace el=mechanics::elastic;namespace num=mechanics::numerics;namespace ac=mechanics::acoustics;
    try {
        el::ClampedCircularPlate plate;el::NormalForcePulse pulse;ac::BaffledPlateRadiation radiation;
        double duration=4,gain=100;unsigned rate=48000;std::size_t count=3;
        std::string output="output/brass-plate.wav",csv,material="brass";
        // First select the material, then apply explicit property overrides.
        for(int i=1;i<argc;++i) if(std::string(argv[i])=="--material"&&i+1<argc) material=argv[++i];
        if(material=="brass") plate.material={"Illustrative brass",8500,100e9,.34,.0006};
        else if(material=="steel") plate.material={"Illustrative steel",7800,200e9,.30,.0006};
        else if(material=="aluminium") plate.material={"Illustrative aluminium",2700,69e9,.33,.0006};
        else throw std::invalid_argument("unknown material");
        for(int i=1;i<argc;++i) {
            std::string a=argv[i];if(a=="--help"||a=="-h") {usage();return 0;}
            if(i+1>=argc) throw std::invalid_argument("missing value for "+a);
            std::string value=argv[++i];
            auto number=[&] {std::size_t consumed;double x=std::stod(value,&consumed);if(consumed!=value.size()||!std::isfinite(x)) throw std::invalid_argument("invalid value for "+a);return x;};
            if(a=="--output") output=value;else if(a=="--csv") csv=value;else if(a=="--material") {}
            else if(a=="--radius") plate.radius=number();else if(a=="--thickness") plate.thickness=number();
            else if(a=="--loss") plate.material.loss_factor=number();else if(a=="--impulse") pulse.impulse=number();
            else if(a=="--pulse") pulse.duration=number();else if(a=="--distance") radiation.listener.distance=number();
            else if(a=="--duration") duration=number();else if(a=="--gain") gain=number();
            else if(a=="--sample-rate") {double x=number();if(x<8000||x>192000||std::floor(x)!=x) throw std::invalid_argument("invalid sample rate");rate=unsigned(x);}
            else if(a=="--modes") {double x=number();if(x<1||x>3||std::floor(x)!=x) throw std::invalid_argument("invalid mode count");count=std::size_t(x);}
            else throw std::invalid_argument("unknown option: "+a);
        }
        el::pulse_force(pulse,0);
        if(!csv.empty()&&std::filesystem::absolute(csv).lexically_normal()==std::filesystem::absolute(output).lexically_normal())
            throw std::invalid_argument("WAV and CSV must have different paths");
        if(duration<pulse.start+pulse.duration+radiation.listener.distance/radiation.medium.sound_speed||duration>30
            ||!std::isfinite(duration)||!std::isfinite(gain)||gain<=0||gain>1e6||pulse.duration<4./rate)
            throw std::invalid_argument("invalid duration, playback gain or pulse duration (>= 4 samples required)");
        auto model=num::analyse_modes(plate,count);ac::validate_model(radiation,model);
        for(const auto& mode:model.modes) if(mode.angular_frequency/(2*std::numbers::pi)>.4*rate)
            throw std::invalid_argument("mode too close to Nyquist; use fewer modes or a higher sample rate");
        el::VibrationalState state;state.displacements.resize(count);state.momenta.resize(count);
        std::ofstream observations;
        if(!csv.empty()) {
            auto parent=std::filesystem::path(csv).parent_path();if(!parent.empty()) std::filesystem::create_directories(parent);
            observations.open(csv);if(!observations) throw std::runtime_error("cannot write observations");
            observations<<"receiver_time_s,source_time_s,centre_displacement_m,mechanical_energy_J,pressure_Pa,source_force_N\n"<<std::setprecision(14);
        }
        auto samples=std::size_t(std::ceil(duration*rate));std::vector<double> pressures(samples);
        double delay=ac::propagation_delay(radiation),peak_pressure=0,peak_energy=0,peak_displacement=0;
        for(std::size_t i=0;i<samples;++i) {
            double receiver_time=double(i)/rate,source_time=receiver_time-delay,force=0;
            if(source_time>=0) {
                double dt=source_time-state.time;
                double midpoint_force=el::pulse_force(pulse,state.time+dt/2);
                state=num::evolve_step(model,state,dt,std::vector<double>(count,midpoint_force));
                force=el::pulse_force(pulse,source_time);
                pressures[i]=ac::radiated_pressure(radiation,model,state,std::vector<double>(count,force));
            }
            double displacement=0;for(double q:state.displacements) displacement+=q;
            double energy=el::total_energy(model,state);
            peak_pressure=std::max(peak_pressure,std::abs(pressures[i]));peak_energy=std::max(peak_energy,energy);
            peak_displacement=std::max(peak_displacement,std::abs(displacement));
            if(observations) observations<<receiver_time<<','<<source_time<<','<<displacement<<','<<energy<<','<<pressures[i]<<','<<force<<'\n';
        }
        if(observations.is_open()&&!observations) throw std::runtime_error("observation write failed");
        mechanics::presentation::write_wav(output,pressures,rate,gain);
        std::cout<<std::setprecision(8)<<plate.material.name<<"; radius "<<plate.radius<<" m; thickness "<<plate.thickness<<" m\n";
        for(std::size_t i=0;i<count;++i) std::cout<<"Mode "<<i+1<<": "<<model.modes[i].angular_frequency/(2*std::numbers::pi)<<" Hz, modal mass "<<model.modes[i].modal_mass<<" kg\n";
        std::cout<<"Peak pressure: "<<peak_pressure<<" Pa; playback peak: "<<peak_pressure*gain<<"\n"
            <<"Peak elastic-system energy: "<<peak_energy<<" J; centre deflection: "<<peak_displacement<<" m\n"
            <<"Propagation delay: "<<delay<<" s; WAV saved: "<<output<<"\n";
        if(!csv.empty()) std::cout<<"Physical observations saved: "<<csv<<'\n';
        return 0;
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 2;}
}
