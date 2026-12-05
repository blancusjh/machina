#pragma once

#include <antikythera/antikythera.hpp>

namespace mechanics::examples {

enum class LunarPhase {
    New,
    WaxingCrescent,
    FirstQuarter,
    WaxingGibbous,
    Full,
    WaningGibbous,
    LastQuarter,
    WaningCrescent
};


struct AstronomicalReading {
    double calendar_days{}, solar_longitude{}, lunar_longitude{}; // degrees
    double phase_turn{}, illuminated_fraction{};
    LunarPhase phase{LunarPhase::New};
    unsigned egyptian_month{}, egyptian_day{1};
    unsigned solar_sign{}, lunar_sign{};
    unsigned metonic_cell{1}, metonic_year{1}, metonic_month{};
    unsigned saros_cell{1}, games_year{1}, callippic_quarter{1}, exeligmos_hours{};
    bool solar_eclipse_cell{}, lunar_eclipse_cell{};
    std::optional<double> lunar_speed_departure;
};


// Read-only geometric observations of the mechanism, never prescribed motion.
double dial_turns(const Antikythera &, const PhysicalState &, const std::string &name);


AstronomicalReading read_astronomy(const Antikythera &, const PhysicalState &);


const char *lunar_phase_name(LunarPhase);


}

namespace mechanics {

using examples::LunarPhase;
using examples::AstronomicalReading;
using examples::dial_turns;
using examples::read_astronomy;
using examples::lunar_phase_name;

}
