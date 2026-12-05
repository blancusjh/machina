#pragma once
#include <cstdint>
#include <filesystem>
#include <vector>

namespace mechanics::presentation {
// Audio conversion only: Pa are multiplied by an explicit playback gain.
// No normalization, compression or alteration of the physical simulation.
void write_wav(const std::filesystem::path&,const std::vector<double>& pressure_pa,
    std::uint32_t sample_rate,double gain_per_pascal);
}
