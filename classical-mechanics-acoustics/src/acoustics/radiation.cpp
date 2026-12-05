#include <mechanics/acoustics/model.hpp>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace mechanics::acoustics {
void validate_model(const BaffledPlateRadiation& a,const elastic::VibrationalModel& m) {
    elastic::validate_model(m);
    if(!std::isfinite(a.medium.density)||a.medium.density<=0||!std::isfinite(a.medium.sound_speed)||a.medium.sound_speed<=0
        ||!std::isfinite(a.listener.distance)||a.listener.distance<10*m.plate.radius)
        throw std::invalid_argument("positive acoustic medium and far-field distance >= 10 radii required");
    // On-axis approximation also neglects phase differences across the plate.
    for(const auto& mode:m.modes) if(mode.angular_frequency*m.plate.radius*m.plate.radius/(2*a.medium.sound_speed*a.listener.distance)>.25)
        throw std::invalid_argument("listener too close for modal far-field phase approximation");
}
double propagation_delay(const BaffledPlateRadiation& m) {
    if(!std::isfinite(m.listener.distance)||m.listener.distance<=0||!std::isfinite(m.medium.sound_speed)||m.medium.sound_speed<=0)
        throw std::invalid_argument("invalid acoustic propagation parameters");
    return m.listener.distance/m.medium.sound_speed;
}
double radiated_pressure(const BaffledPlateRadiation& a,const elastic::VibrationalModel& m,
    const elastic::VibrationalState& s,const std::vector<double>& forces) {
    validate_model(a,m);elastic::validate_state(m,s);
    if(!forces.empty()&&forces.size()!=m.modes.size()) throw std::invalid_argument("acoustic load dimensions");
    double volume_acceleration=0;
    for(std::size_t i=0;i<m.modes.size();++i) {
        double force=forces.empty()?0:forces[i];
        if(!std::isfinite(force)) throw std::invalid_argument("nonfinite acoustic load");
        const auto& mode=m.modes[i];double v=s.momenta[i]/mode.modal_mass;
        double acceleration=force/mode.modal_mass-2*mode.damping_ratio*mode.angular_frequency*v
            -mode.angular_frequency*mode.angular_frequency*s.displacements[i];
        volume_acceleration+=mode.area_integral*acceleration;
    }
    double pressure=a.medium.density*volume_acceleration/(2*std::numbers::pi*a.listener.distance);
    if(!std::isfinite(pressure)) throw std::runtime_error("nonfinite radiated pressure");
    return pressure;
}
}
