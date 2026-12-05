#pragma once
#include <mechanics/numerics/evolution.hpp>
#include <mechanics/numerics/scene_sound.hpp>
#include <SDL_audio.h>
#include <condition_variable>
#include <mutex>
#include <thread>

namespace mechanics::presentation {
struct LiveSceneControls {
    bool paused{},muted{},motor{true};
    int integrator{};
    double crank_speed{1},torque{},time_scale{1},volume{.35};
};
struct MeshSoundSource {std::string name;double force{},tooth_rate{},phase{};};
struct LiveSceneSnapshot {
    PhysicalState state;
    EvolutionDiagnostics diagnostics;
    double vibrational_energy{},peak_pressure{},queue_seconds{},calculation_seconds{};
    std::size_t audio_frames{},clipped_samples{};
    std::string error;
    std::vector<MeshSoundSource> sources;
    bool paused{};
};
// The worker owns evolution. The SDL playback queue supplies the clock; the
// render thread only submits controls and reads complete snapshots.
class LiveSceneAudio {
public:
    static constexpr unsigned sample_rate=48000,block_frames=200;
    static constexpr double playback_gain=5000000;
    LiveSceneAudio(const GearTrain&,const PhysicalState&,LiveSceneControls,bool capture=false);
    ~LiveSceneAudio();
    LiveSceneAudio(const LiveSceneAudio&)=delete;
    LiveSceneAudio& operator=(const LiveSceneAudio&)=delete;
    void set_controls(const LiveSceneControls&);
    void reset();
    void single_step();
    LiveSceneSnapshot snapshot() const;
    void stop();
    std::vector<double> captured_audio() const;
private:
    GearTrain train_;
    PhysicalState initial_;
    elastic::GearSceneSound sound_model_;
    LiveSceneControls controls_;
    mutable std::mutex mutex_;
    std::condition_variable condition_;
    LiveSceneSnapshot snapshot_;
    std::vector<double> capture_;
    bool capturing_{};
    std::size_t reset_number_{},step_number_{};
    SDL_AudioDeviceID device_{};
    std::jthread worker_;
    void run(std::stop_token);
};
}
