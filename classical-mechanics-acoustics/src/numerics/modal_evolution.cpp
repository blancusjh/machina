#include <mechanics/numerics/modal_evolution.hpp>
#include <cmath>
#include <stdexcept>

namespace mechanics::numerics {
elastic::VibrationalState evolve_step(const elastic::VibrationalModel& m,const elastic::VibrationalState& s,
    double dt,const std::vector<double>& forces,DampedModalExact) {
    elastic::validate_model(m);elastic::validate_state(m,s);
    if(!std::isfinite(dt)||dt<0||!std::isfinite(s.time+dt)||(dt>0&&s.time+dt==s.time))
        throw std::invalid_argument("invalid vibrational time increment");
    if(!forces.empty()&&forces.size()!=m.modes.size()) throw std::invalid_argument("modal load dimensions");
    for(double f:forces) if(!std::isfinite(f)) throw std::invalid_argument("nonfinite modal force");
    auto next=s;if(dt==0) return next;
    for(std::size_t i=0;i<m.modes.size();++i) {
        const auto& mode=m.modes[i];double w=mode.angular_frequency,mass=mode.modal_mass;
        double alpha=mode.damping_ratio*w,beta=w*std::sqrt(1-mode.damping_ratio*mode.damping_ratio);
        double equilibrium=(forces.empty()?0:forces[i])/(mass*w*w);
        double y=s.displacements[i]-equilibrium,v=s.momenta[i]/mass;
        double decay=std::exp(-alpha*dt),c=std::cos(beta*dt),sine=std::sin(beta*dt)/beta;
        next.displacements[i]=equilibrium+decay*(y*c+(v+alpha*y)*sine);
        next.momenta[i]=mass*decay*(v*c-(w*w*y+alpha*v)*sine);
    }
    next.time=s.time+dt;elastic::validate_state(m,next);return next;
}
}
