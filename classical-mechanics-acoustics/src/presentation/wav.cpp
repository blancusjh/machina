#include <mechanics/presentation/wav.hpp>
#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>

namespace mechanics::presentation {
void write_wav(const std::filesystem::path& path,const std::vector<double>& pressure,std::uint32_t rate,double gain) {
    if(rate<8000||rate>192000||!std::isfinite(gain)||gain<=0
        ||pressure.size()>(std::numeric_limits<std::uint32_t>::max()-36)/2)
        throw std::invalid_argument("invalid WAV output parameters");
    for(double p:pressure) if(!std::isfinite(p)||!std::isfinite(p*gain)||std::abs(p*gain)>1)
        throw std::invalid_argument("WAV would clip; reduce --gain or --impulse");
    if(!path.parent_path().empty()) std::filesystem::create_directories(path.parent_path());
    std::ofstream out(path,std::ios::binary);if(!out) throw std::runtime_error("cannot write WAV: "+path.string());
    auto u16=[&](std::uint16_t x){char bytes[]={char(x&255),char((x>>8)&255)};out.write(bytes,2);};
    auto u32=[&](std::uint32_t x){char bytes[]={char(x&255),char((x>>8)&255),char((x>>16)&255),char((x>>24)&255)};out.write(bytes,4);};
    auto bytes=std::uint32_t(pressure.size()*2);
    out.write("RIFF",4);u32(36+bytes);out.write("WAVEfmt ",8);u32(16);u16(1);u16(1);u32(rate);u32(rate*2);u16(2);u16(16);
    out.write("data",4);u32(bytes);
    for(double p:pressure) u16(static_cast<std::uint16_t>(static_cast<std::int16_t>(std::lround(p*gain*32767))));
    if(!out) throw std::runtime_error("WAV write failed");
}
}
