#include <mechanics/presentation/live_audio.hpp>
#include <SDL.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <thread>

using namespace mechanics;
namespace {
void check(bool test,const char* message) {if(!test) throw std::runtime_error(message);}
template<class Predicate> void until(Predicate predicate) {
    auto deadline=std::chrono::steady_clock::now()+std::chrono::seconds(8);
    while(!predicate()) {if(std::chrono::steady_clock::now()>deadline) throw std::runtime_error("audio worker timed out");std::this_thread::sleep_for(std::chrono::milliseconds(5));}
}
}
int main() {
    try {
        SDL_setenv("SDL_AUDIODRIVER","dummy",1);
        Antikythera train;for(std::size_t i=0;i<train.model.rotating_bodies.size();++i) train.model.bearings.push_back({i,1e-6});
        presentation::LiveSceneControls controls;controls.paused=true;controls.muted=true;
        presentation::LiveSceneAudio audio(train,train.initial_state,controls,true);
        std::this_thread::sleep_for(std::chrono::milliseconds(30));check(audio.snapshot().state.time==0,"paused scene advanced");
        audio.single_step();until([&]{return audio.snapshot().state.time>0;});
        auto stepped=audio.snapshot();check(std::abs(stepped.state.time-1./240)<1e-14,"single-step size");
        check(stepped.audio_frames==0,"paused step queued playback");
        controls.paused=false;audio.set_controls(controls);
        until([&]{return audio.snapshot().audio_frames>=2400||!audio.snapshot().error.empty();});
        controls.paused=true;audio.set_controls(controls);
        until([&]{return audio.snapshot().paused||!audio.snapshot().error.empty();});auto paused=audio.snapshot();
        check(paused.error.empty(),paused.error.c_str());auto muted=audio.captured_audio();
        check(!muted.empty()&&std::all_of(muted.begin(),muted.end(),[](double sample){return sample==0;}),"mute did not silence playback");
        std::this_thread::sleep_for(std::chrono::milliseconds(30));check(audio.snapshot().state.time==paused.state.time,"physics advanced while paused");
        check(audio.snapshot().queue_seconds==0,"pause retained stale audio");
        controls.muted=false;controls.paused=false;controls.time_scale=3;audio.set_controls(controls);
        auto before=audio.snapshot().audio_frames;
        until([&]{return audio.snapshot().audio_frames>=before+4800||!audio.snapshot().error.empty();});
        controls.paused=true;audio.set_controls(controls);
        until([&]{return audio.snapshot().paused||!audio.snapshot().error.empty();});
        check(audio.snapshot().error.empty(),audio.snapshot().error.c_str());
        auto captured=audio.captured_audio();check(std::any_of(captured.begin()+muted.size(),captured.end(),[](double sample){return sample!=0;}),"active scene emitted no live audio");
        audio.reset();until([&]{return audio.snapshot().state.time==0;});
        check(audio.snapshot().vibrational_energy==0,"reset retained elastic energy");
        check(audio.snapshot().peak_pressure==0,"reset retained sound pressure");
        audio.stop();
        std::cout<<"PASS live queue clock, pause, step, mute, 3x speed, audible PCM and reset\n";
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
    SDL_Quit();return 0;
}
