#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include <antikythera/astronomy.hpp>
#include <mechanics/physics/kinematics/rigid_motion.hpp>
#include <mechanics/physics/observables/momentum.hpp>

namespace mechanics::examples {

namespace {

constexpr double minimum_observed_solar_angular_velocity = 1e-12; // rad/s

constexpr double tau = 2 * std::numbers::pi;


double fraction(double value) {
    return value - std::floor(value);
}


const Dial &dial(const Antikythera &train, const std::string &name) {
    auto index =
        std::find_if(train.dials.begin(), train.dials.end(), [&](const Dial &observation_dial) {
            return observation_dial.name == name;
        });

    if (index == train.dials.end())
        throw std::invalid_argument("missing astronomical dial: " + name);

    return *index;
}


}


double dial_turns(const Antikythera &train, const PhysicalState &state, const std::string &name) {
    const auto &observation_dial = dial(train, name);

    return observation_dial.sign * state.hinged(observation_dial.body).angle() / tau;
}


AstronomicalReading read_astronomy(const Antikythera &train, const PhysicalState &state) {

    if (state.bodies().size() != train.model.bodies().size())
        throw std::invalid_argument("astronomical reading requires the assembly state");
    AstronomicalReading reading;
    double sun = dial_turns(train, state, "sun"), moon = dial_turns(train, state, "moon");
    reading.calendar_days = sun * 365.2422;
    reading.solar_longitude = fraction(sun) * 360;
    reading.lunar_longitude = fraction(moon) * 360;
    reading.solar_sign = std::min(11u, unsigned(reading.solar_longitude / 30));
    reading.lunar_sign = std::min(11u, unsigned(reading.lunar_longitude / 30));
    double egyptian_day_of_year = fraction(sun) * 365;
    reading.egyptian_month = std::min(12u, unsigned(egyptian_day_of_year / 30));
    reading.egyptian_day = unsigned(egyptian_day_of_year - reading.egyptian_month * 30) + 1;
    reading.phase_turn = fraction(moon - sun);
    reading.illuminated_fraction = (1 - std::cos(tau * reading.phase_turn)) / 2;
    double phase = reading.phase_turn;
    reading.phase = phase < .03 || phase > .97 ? LunarPhase::New
                    : phase < .22              ? LunarPhase::WaxingCrescent
                    : phase < .28              ? LunarPhase::FirstQuarter
                    : phase < .47              ? LunarPhase::WaxingGibbous
                    : phase < .53              ? LunarPhase::Full
                    : phase < .72              ? LunarPhase::WaningGibbous
                    : phase < .78              ? LunarPhase::LastQuarter
                                               : LunarPhase::WaningCrescent;
    double metonic_progress = fraction(dial_turns(train, state, "metonic") / 5);
    reading.metonic_cell = std::min(234u, unsigned(metonic_progress * 235)) + 1;
    reading.metonic_year = std::min(18u, unsigned(metonic_progress * 19)) + 1;
    reading.metonic_month = (reading.metonic_cell - 1) % 12;
    double saros_progress = fraction(dial_turns(train, state, "saros") / 4);
    reading.saros_cell = std::min(222u, unsigned(saros_progress * 223)) + 1;
    // Same illustrative eclipse cells as the HTML, not historical records.
    double month_ratio = 29.530589 / 27.212221,
           node_longitude = std::fmod(8 + (reading.saros_cell - 1) * 360 * month_ratio, 360);
    auto node_distance = [](double value) {
        double node_phase = std::fmod(value, 180);

        return std::min(node_phase, 180 - node_phase);
    };
    reading.solar_eclipse_cell = node_distance(node_longitude) < 15.4;
    reading.lunar_eclipse_cell =
        node_distance(std::fmod(node_longitude + 180 * month_ratio, 360)) < 11;
    reading.games_year =
        std::min(3u, unsigned(fraction(dial_turns(train, state, "games")) * 4)) + 1;
    reading.callippic_quarter =
        std::min(3u, unsigned(fraction(dial_turns(train, state, "callippic")) * 4)) + 1;
    constexpr unsigned corrections[] = {0, 8, 20};
    reading.exeligmos_hours =
        corrections[std::min(2u, unsigned(fraction(dial_turns(train, state, "exeligmos")) * 3))];
    const auto &solar_dial = dial(train, "sun");
    const auto &lunar_dial = dial(train, "moon");
    double solar_angular_velocity =
        solar_dial.sign * train.model.angular_velocities(state)[solar_dial.body];
    double lunar_angular_velocity =
        lunar_dial.sign * train.model.angular_velocities(state)[lunar_dial.body];

    if (std::abs(solar_angular_velocity) > minimum_observed_solar_angular_velocity)
        reading.lunar_speed_departure =
            lunar_angular_velocity / (solar_angular_velocity * (254. / 19)) - 1;

    return reading;
}


const char *lunar_phase_name(LunarPhase phase) {
    constexpr const char *names[] = {"New Moon",       "Waxing crescent", "First quarter",
                                     "Waxing gibbous", "Full Moon",       "Waning gibbous",
                                     "Last quarter",   "Waning crescent"};
    auto index = static_cast<unsigned>(phase);

    if (index >= 8)
        throw std::invalid_argument("invalid lunar phase");

    return names[index];
}


}
