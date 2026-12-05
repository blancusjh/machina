#include <mechanics/numerics/scene_sound.hpp>
#include <mechanics/numerics/evolution.hpp>
#include <mechanics/presentation/wav.hpp>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <string>

int main(int argc,char** argv) {
    using namespace mechanics;
    try {
        double duration=4,speed=1,gain=1750000;std::string path="output/scene-sound.wav",csv;int selected_mesh=-1;bool list_meshes=false;
        for(int i=1;i<argc;++i) {
            std::string option=argv[i];if(option=="--help") {std::cout<<"Usage: mechanics_scene_sound [--duration seconds] [--speed rad/s] [--gain per_Pa] [--output file.wav] [--mesh -1|0..17] [--csv trace.csv] [--list-meshes]\n";return 0;}
            if(option=="--list-meshes") {list_meshes=true;continue;}
            if(i+1==argc) throw std::invalid_argument("missing option value");std::string value=argv[++i];
            if(option=="--output") path=value;
            else if(option=="--csv") csv=value;
            else {std::size_t consumed;double number=std::stod(value,&consumed);if(consumed!=value.size()||!std::isfinite(number)) throw std::invalid_argument("invalid number");
                if(option=="--duration") duration=number;else if(option=="--speed") speed=number;else if(option=="--gain") gain=number;
                else if(option=="--mesh"&&number>=-1&&number<18&&std::floor(number)==number) selected_mesh=int(number);
                else throw std::invalid_argument("unknown option or invalid mesh");}
        }
        if(duration<=0||duration>30||std::abs(speed)>2||gain<=0) throw std::invalid_argument("invalid scene sound parameters");
        Antikythera train;
        for(std::size_t i=0;i<train.model.rotating_bodies.size();++i) train.model.bearings.push_back({i,1e-6});
        elastic::GearSceneSound model(train);model.cover_modes=numerics::analyse_modes(model.cover);
        if(list_meshes) {for(std::size_t i=0;i<model.meshes.size();++i) std::cout<<i<<"  "<<model.meshes[i].name<<'\n';return 0;}
        if(selected_mesh>=0) std::cout<<"Isolated acoustic excitation: "<<model.meshes[selected_mesh].name<<'\n';
        elastic::GearSoundState sound;sound.meshes.resize(model.meshes.size());sound.cover_displacements.resize(model.cover_modes.size());sound.cover_momenta.resize(model.cover_modes.size());
        numerics::SceneSoundEvolution evolution;auto state=train.initial_state;
        std::ofstream trace;
        if(!csv.empty()) {
            if(!std::filesystem::path(csv).parent_path().empty()) std::filesystem::create_directories(std::filesystem::path(csv).parent_path());
            trace.open(csv);if(!trace) throw std::runtime_error("cannot write trace");
            trace<<"time_s,pressure_rms_Pa,pressure_peak_Pa";
            for(std::size_t i=0;i<model.meshes.size();++i) trace<<",mesh_"<<i<<"_force_N,mesh_"<<i<<"_phase,mesh_"<<i<<"_rate_Hz";
            trace<<'\n'<<std::setprecision(16);
        }
        PhysicalInputs inputs;inputs.rotating_torques.resize(train.model.rotating_bodies.size());
        std::vector<double> previous_forces(model.meshes.size()),forces=previous_forces,pressure;
        constexpr double dt=1./240;double peak=0;
        auto start=std::chrono::steady_clock::now();
        for(std::size_t step=0;step<std::size_t(std::ceil(duration*240));++step) {
            double omega=angular_velocity(train.model.rotating_bodies[train.drive],state.rotating_bodies[train.drive]);
            inputs.rotating_torques[train.drive]=std::clamp(.0001*(-speed-omega),-.0004,.0004);
            auto result=evolve_step(train.model,state,dt,inputs);
            for(std::size_t i=0;i<forces.size();++i) forces[i]=result.diagnostics.gear_impulses[i]/dt;
            if(selected_mesh>=0) for(std::size_t i=0;i<forces.size();++i) if(i!=std::size_t(selected_mesh)) forces[i]=0;
            auto audio=evolution.evolve_step(model,sound,state,result.state,previous_forces,forces,200);
            if(trace) {
                double squared=0,block_peak=0;for(double p:audio.pressure) {squared+=p*p;block_peak=std::max(block_peak,std::abs(p));}
                trace<<result.state.time<<','<<std::sqrt(squared/audio.pressure.size())<<','<<block_peak;
                for(std::size_t i=0;i<model.meshes.size();++i) {
                    const auto& mesh=model.meshes[i];
                    trace<<','<<forces[i]<<','<<elastic::tooth_phase(mesh,result.state)
                        <<','<<std::abs(elastic::tooth_passing_rate(model,mesh,result.state));
                }
                trace<<'\n';
            }
            for(double p:audio.pressure) peak=std::max(peak,std::abs(p));
            pressure.insert(pressure.end(),audio.pressure.begin(),audio.pressure.end());sound=std::move(audio.state);state=std::move(result.state);previous_forces=forces;
        }
        double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        presentation::write_wav(path,pressure,48000,gain);
        std::cout<<"Physical scene sound: "<<path<<"\nPeak pressure: "<<peak<<" Pa; playback peak: "<<peak*gain
            <<"\nPhysical time: "<<state.time<<" s; computation: "<<elapsed<<" s\n";
    } catch(const std::exception& error) {std::cerr<<error.what()<<'\n';return 2;}
}
