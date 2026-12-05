#include <mechanics/presentation/live_audio.hpp>
#include <SDL.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>

namespace mechanics::presentation {
LiveSceneAudio::LiveSceneAudio(const GearTrain& train,const PhysicalState& initial,LiveSceneControls controls,bool capture)
    :train_(train),initial_(initial),sound_model_(train),controls_(controls),capturing_(capture) {
    sound_model_.cover_modes=numerics::analyse_modes(sound_model_.cover);
    elastic::validate_model(sound_model_);validate_model(train_.model);validate_state(train_.model,initial_);
    set_controls(controls);snapshot_.state=initial;snapshot_.paused=controls.paused;
    for(const auto& mesh:sound_model_.meshes) snapshot_.sources.push_back({mesh.name,0,
        std::abs(elastic::tooth_passing_rate(sound_model_,mesh,initial)),elastic::tooth_phase(mesh,initial)});
    if(SDL_InitSubSystem(SDL_INIT_AUDIO)!=0) throw std::runtime_error(SDL_GetError());
    SDL_AudioSpec wanted{},obtained{};wanted.freq=sample_rate;wanted.format=AUDIO_F32SYS;wanted.channels=1;wanted.samples=256;
    device_=SDL_OpenAudioDevice(nullptr,0,&wanted,&obtained,0);
    if(!device_) throw std::runtime_error(std::string("audio output: ")+SDL_GetError());
    try {worker_=std::jthread([this](std::stop_token stop){run(stop);});}
    catch(...) {SDL_CloseAudioDevice(device_);device_=0;throw;}
}
LiveSceneAudio::~LiveSceneAudio() {stop();if(device_) SDL_CloseAudioDevice(device_);}
void LiveSceneAudio::stop() {if(worker_.joinable()) {worker_.request_stop();condition_.notify_all();worker_.join();}}
void LiveSceneAudio::set_controls(const LiveSceneControls& controls) {
    if(!std::isfinite(controls.crank_speed)||std::abs(controls.crank_speed)>2||!std::isfinite(controls.torque)||std::abs(controls.torque)>.001
        ||!std::isfinite(controls.time_scale)||controls.time_scale<.1||controls.time_scale>3
        ||!std::isfinite(controls.volume)||controls.volume<0||controls.volume>1||(controls.integrator!=0&&controls.integrator!=1))
        throw std::invalid_argument("invalid live scene controls");
    {std::lock_guard lock(mutex_);controls_=controls;}condition_.notify_all();
}
void LiveSceneAudio::reset() {{std::lock_guard lock(mutex_);++reset_number_;}condition_.notify_all();}
void LiveSceneAudio::single_step() {{std::lock_guard lock(mutex_);++step_number_;}condition_.notify_all();}
LiveSceneSnapshot LiveSceneAudio::snapshot() const {std::lock_guard lock(mutex_);return snapshot_;}
std::vector<double> LiveSceneAudio::captured_audio() const {std::lock_guard lock(mutex_);return capture_;}
void LiveSceneAudio::run(std::stop_token stop) {
    try {
        PhysicalState state=initial_;elastic::GearSoundState sound;
        auto initialize_sound=[&] {
            sound={};sound.time=state.time;sound.meshes.resize(sound_model_.meshes.size());
            sound.cover_displacements.resize(sound_model_.cover_modes.size());sound.cover_momenta.resize(sound_model_.cover_modes.size());
        };
        initialize_sound();numerics::SceneSoundEvolution evolution(sample_rate);
        std::vector<double> last_forces(sound_model_.meshes.size()),forces=last_forces;
        PhysicalInputs inputs;inputs.rotating_torques.resize(train_.model.rotating_bodies.size());
        std::size_t last_reset=0,last_step=0,frames=0,clipped=0;
        double gain=0,last_scale=0;bool playing=false;
        constexpr unsigned target_frames=800;
        while(!stop.stop_requested()) {
            LiveSceneControls controls;std::size_t reset,step;
            {std::lock_guard lock(mutex_);controls=controls_;reset=reset_number_;step=step_number_;}
            if(reset!=last_reset) {
                SDL_PauseAudioDevice(device_,1);SDL_ClearQueuedAudio(device_);playing=false;
                state=train_.initial_state;initialize_sound();evolution.reset();std::fill(last_forces.begin(),last_forces.end(),0);
                gain=0;last_reset=reset;
                std::lock_guard lock(mutex_);snapshot_.state=state;snapshot_.diagnostics={};snapshot_.vibrational_energy=0;snapshot_.peak_pressure=0;
            }
            bool stepping=controls.paused&&step!=last_step;
            if(controls.paused&&!stepping) {
                if(playing) {SDL_PauseAudioDevice(device_,1);SDL_ClearQueuedAudio(device_);playing=false;gain=0;}
                {std::lock_guard lock(mutex_);snapshot_.queue_seconds=0;snapshot_.paused=true;}
                std::unique_lock lock(mutex_);condition_.wait_for(lock,std::chrono::milliseconds(10));continue;
            }
            if(last_scale!=controls.time_scale) {SDL_ClearQueuedAudio(device_);last_scale=controls.time_scale;}
            unsigned queued=SDL_GetQueuedAudioSize(device_)/sizeof(float);
            if(!stepping&&queued>=target_frames) {
                std::unique_lock lock(mutex_);condition_.wait_for(lock,std::chrono::milliseconds(1));continue;
            }
            auto started=std::chrono::steady_clock::now();double dt=(stepping?1:controls.time_scale)*block_frames/sample_rate;
            inputs.rotating_torques[train_.drive]=controls.torque;
            if(controls.motor) {
                double speed=angular_velocity(train_.model.rotating_bodies[train_.drive],state.rotating_bodies[train_.drive]);
                inputs.rotating_torques[train_.drive]+=std::clamp(.0001*(-controls.crank_speed-speed),-.0004,.0004);
            }
            auto result=controls.integrator==0?evolve_step(train_.model,state,dt,inputs,VelocityVerlet{}):
                evolve_step(train_.model,state,dt,inputs,SymplecticEuler{});
            for(std::size_t i=0;i<forces.size();++i) forces[i]=result.diagnostics.gear_impulses[i]/dt;
            auto acoustic=evolution.evolve_step(sound_model_,sound,state,result.state,last_forces,forces,block_frames);
            state=std::move(result.state);sound=std::move(acoustic.state);last_forces=forces;
            double energy=elastic::vibrational_energy(sound_model_,sound,state),peak=0;
            std::array<float,block_frames> samples{};
            double target_gain=controls.muted?0:controls.volume*playback_gain;
            for(unsigned i=0;i<block_frames;++i) {
                peak=std::max(peak,std::abs(acoustic.pressure[i]));gain+=(target_gain-gain)*.005;
                double output=acoustic.pressure[i]*gain;
                if(std::abs(output)>.95) ++clipped;
                samples[i]=float(std::clamp(output,-.95,.95));
            }
            if(stepping) {
                last_step=step;SDL_PauseAudioDevice(device_,1);SDL_ClearQueuedAudio(device_);playing=false;gain=0;
            } else {
                if(SDL_QueueAudio(device_,samples.data(),unsigned(samples.size()*sizeof(float)))<0) throw std::runtime_error(SDL_GetError());
                if(!playing) {SDL_PauseAudioDevice(device_,0);playing=true;}
                frames+=block_frames;
            }
            double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
            std::vector<MeshSoundSource> sources;
            for(std::size_t i=0;i<sound_model_.meshes.size();++i) {
                const auto& mesh=sound_model_.meshes[i];sources.push_back({mesh.name,forces[i],
                    std::abs(elastic::tooth_passing_rate(sound_model_,mesh,state)),elastic::tooth_phase(mesh,state)});
            }
            {
                std::lock_guard lock(mutex_);snapshot_={state,std::move(result.diagnostics),energy,peak,
                    double(SDL_GetQueuedAudioSize(device_))/sizeof(float)/sample_rate,elapsed,frames,clipped,{},std::move(sources),controls.paused};
                if(capturing_&&!stepping&&capture_.size()<sample_rate*120u) capture_.insert(capture_.end(),samples.begin(),samples.end());
            }
        }
    } catch(const std::exception& error) {std::lock_guard lock(mutex_);snapshot_.error=error.what();}
    SDL_PauseAudioDevice(device_,1);SDL_ClearQueuedAudio(device_);
}
}
