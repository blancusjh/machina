#include <mechanics/mechanisms/astronomy.hpp>
#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace mechanics {
namespace {
constexpr double tau=2*std::numbers::pi;
double fraction(double x) { return x-std::floor(x); }
const Dial& dial(const GearTrain& t,const std::string& name) {
    auto i=std::find_if(t.dials.begin(),t.dials.end(),[&](const Dial& d){return d.name==name;});
    if(i==t.dials.end()) throw std::invalid_argument("missing astronomical dial: "+name);
    return *i;
}
}
double dial_turns(const GearTrain& t,const PhysicalState& s,const std::string& name) {
    const auto& d=dial(t,name);return d.sign*s.rotating_bodies.at(d.body).angle/tau;
}
AstronomicalReading read_astronomy(const GearTrain& t,const PhysicalState& s) {
    validate_model(t.model);validate_state(t.model,s);
    AstronomicalReading r;
    double sun=dial_turns(t,s,"sun"),moon=dial_turns(t,s,"moon");
    r.calendar_days=sun*365.2422;
    r.solar_longitude=fraction(sun)*360;r.lunar_longitude=fraction(moon)*360;
    r.solar_sign=std::min(11u,unsigned(r.solar_longitude/30));
    r.lunar_sign=std::min(11u,unsigned(r.lunar_longitude/30));
    double egypt=fraction(sun)*365;
    r.egyptian_month=std::min(12u,unsigned(egypt/30));
    r.egyptian_day=unsigned(egypt-r.egyptian_month*30)+1;
    r.phase_turn=fraction(moon-sun);
    r.illuminated_fraction=(1-std::cos(tau*r.phase_turn))/2;
    double p=r.phase_turn;
    r.phase=p<.03||p>.97?LunarPhase::New:p<.22?LunarPhase::WaxingCrescent:
        p<.28?LunarPhase::FirstQuarter:p<.47?LunarPhase::WaxingGibbous:
        p<.53?LunarPhase::Full:p<.72?LunarPhase::WaningGibbous:
        p<.78?LunarPhase::LastQuarter:LunarPhase::WaningCrescent;
    double met=fraction(dial_turns(t,s,"metonic")/5);
    r.metonic_cell=std::min(234u,unsigned(met*235))+1;
    r.metonic_year=std::min(18u,unsigned(met*19))+1;
    r.metonic_month=(r.metonic_cell-1)%12;
    double sar=fraction(dial_turns(t,s,"saros")/4);
    r.saros_cell=std::min(222u,unsigned(sar*223))+1;
    // Same illustrative eclipse cells as the HTML, not historical records.
    double k=29.530589/27.212221,F=std::fmod(8+(r.saros_cell-1)*360*k,360);
    auto node_distance=[](double x){double n=std::fmod(x,180);return std::min(n,180-n);};
    r.solar_eclipse_cell=node_distance(F)<15.4;
    r.lunar_eclipse_cell=node_distance(std::fmod(F+180*k,360))<11;
    r.games_year=std::min(3u,unsigned(fraction(dial_turns(t,s,"games"))*4))+1;
    r.callippic_quarter=std::min(3u,unsigned(fraction(dial_turns(t,s,"callippic"))*4))+1;
    constexpr unsigned corrections[]={0,8,20};
    r.exeligmos_hours=corrections[std::min(2u,unsigned(fraction(dial_turns(t,s,"exeligmos"))*3))];
    const auto& sd=dial(t,"sun");const auto& md=dial(t,"moon");
    double ws=sd.sign*angular_velocity(t.model.rotating_bodies.at(sd.body),s.rotating_bodies.at(sd.body));
    double wm=md.sign*angular_velocity(t.model.rotating_bodies.at(md.body),s.rotating_bodies.at(md.body));
    if(std::abs(ws)>1e-12) r.lunar_speed_departure=wm/(ws*(254./19))-1;
    return r;
}
const char* lunar_phase_name(LunarPhase p) {
    constexpr const char* names[]={"New Moon","Waxing crescent","First quarter","Waxing gibbous",
        "Full Moon","Waning gibbous","Last quarter","Waning crescent"};
    auto i=static_cast<unsigned>(p);if(i>=8) throw std::invalid_argument("invalid lunar phase");
    return names[i];
}
}
