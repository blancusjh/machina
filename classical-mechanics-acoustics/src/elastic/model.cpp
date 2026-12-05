#include <mechanics/elastic/model.hpp>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace mechanics::elastic {
namespace {
void require(bool valid,const char* message) {if(!valid) throw std::invalid_argument(message);}
bool positive(double x) {return std::isfinite(x)&&x>0;}
}
void validate_plate(const ClampedCircularPlate& p) {
    require(positive(p.radius)&&positive(p.thickness),"invalid plate dimensions");
    require(p.thickness/p.radius<=.05,"thin-plate approximation requires thickness/radius <= .05");
    const auto& m=p.material;
    require(positive(m.density)&&positive(m.young_modulus),"invalid elastic material");
    require(std::isfinite(m.poisson_ratio)&&m.poisson_ratio>-1&&m.poisson_ratio<.5,"invalid Poisson ratio");
    require(std::isfinite(m.loss_factor)&&m.loss_factor>=0&&m.loss_factor<2,"underdamped material required");
    require(positive(bending_rigidity(p)),"unrepresentable bending rigidity");
}
void validate_model(const VibrationalModel& m) {
    validate_plate(m.plate);require(!m.modes.empty(),"missing elastic modes");
    for(const auto& mode:m.modes) {
        require(positive(mode.wavenumber)&&positive(mode.modal_mass)&&positive(mode.angular_frequency),"invalid elastic mode");
        require(std::isfinite(mode.modified_bessel_weight)&&positive(mode.centre_normalization)
            &&std::isfinite(mode.area_integral),"invalid modal shape");
        require(std::isfinite(mode.damping_ratio)&&mode.damping_ratio>=0&&mode.damping_ratio<1,"invalid modal damping");
    }
}
void validate_state(const VibrationalModel& m,const VibrationalState& s) {
    require(std::isfinite(s.time),"nonfinite vibrational time");
    require(s.displacements.size()==m.modes.size()&&s.momenta.size()==m.modes.size(),"vibrational state/model dimensions");
    for(double q:s.displacements) require(std::isfinite(q),"nonfinite modal displacement");
    for(double p:s.momenta) require(std::isfinite(p),"nonfinite modal momentum");
}
double bending_rigidity(const ClampedCircularPlate& p) {
    return p.material.young_modulus*std::pow(p.thickness,3)/(12*(1-p.material.poisson_ratio*p.material.poisson_ratio));
}
double pulse_force(const NormalForcePulse& p,double time) {
    require(std::isfinite(p.start)&&p.start>=0&&positive(p.duration)&&std::isfinite(p.impulse)&&std::isfinite(time),"invalid force pulse");
    double phase=(time-p.start)/p.duration;
    return phase>0&&phase<1?p.impulse*std::numbers::pi/(2*p.duration)*std::sin(std::numbers::pi*phase):0;
}
double kinetic_energy(const VibrationalModel& m,const VibrationalState& s) {
    validate_state(m,s);double energy=0;
    for(std::size_t i=0;i<m.modes.size();++i) energy+=s.momenta[i]*s.momenta[i]/(2*m.modes[i].modal_mass);
    return energy;
}
double elastic_energy(const VibrationalModel& m,const VibrationalState& s) {
    validate_state(m,s);double energy=0;
    for(std::size_t i=0;i<m.modes.size();++i)
        energy+=.5*m.modes[i].modal_mass*std::pow(m.modes[i].angular_frequency*s.displacements[i],2);
    return energy;
}
double total_energy(const VibrationalModel& m,const VibrationalState& s) {return kinetic_energy(m,s)+elastic_energy(m,s);}
}
