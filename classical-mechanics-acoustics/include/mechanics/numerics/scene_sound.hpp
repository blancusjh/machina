#pragma once
#include <mechanics/elastic/scene_sound.hpp>
#include <array>

namespace mechanics::numerics {
std::vector<elastic::RectangularBendingMode> analyse_modes(const elastic::SimplySupportedPlate&);
struct GearSoundResult {elastic::GearSoundState state;std::vector<double> pressure;};
// Numerical workspace: exact subflow coefficients and a discrete Rayleigh
// propagation history. These are deliberately separate from physical state.
class SceneSoundEvolution {
public:
    explicit SceneSoundEvolution(unsigned sample_rate=48000);
    void reset();
    GearSoundResult evolve_step(const elastic::GearSoundModel&,const elastic::GearSoundState&,
        const PhysicalState& from,const PhysicalState& to,
        const std::vector<double>& previous_mesh_forces,const std::vector<double>& mesh_forces,
        std::size_t frames);
private:
    struct Subflow {double qq{},qp{},pq{},pp{},qf{},pf{},stiffness{},damping{};};
    struct RadiationWeight {std::size_t delay{};double weight{};};
    unsigned rate_,oversampling_{};double step_{};
    std::vector<Subflow> mesh_flows_;
    std::vector<Subflow> cover_flows_;
    std::vector<std::vector<RadiationWeight>> radiation_;
    std::vector<std::vector<double>> history_;
    std::size_t cursor_{};
    std::vector<double> parameters_;
    void prepare(const elastic::GearSoundModel&,double sample_step);
    static Subflow oscillator(double mass,double stiffness,double damping_ratio,double dt);
};
}
