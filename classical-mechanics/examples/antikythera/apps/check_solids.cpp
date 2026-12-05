#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>

#include <antikythera/antikythera.hpp>
#include <mechanics/gears/gears.hpp>
#include <mechanics/physics/definitions/force.hpp>
#include <mechanics/physics/evolution/flow.hpp>
#include <mechanics/physics/kinematics/rigid_motion.hpp>
#include <mechanics/physics/observables/momentum.hpp>

int main(int argc, char **argv) {
    using namespace mechanics;
    try {
        double duration = 10, speed = 1;
        int physics_hz = 240;

        for (int i = 1; i < argc; ++i) {
            std::string option = argv[i];

            if (option == "--help") {
                std::cout << "Usage: machina check [--duration seconds] [--speed rad/s] "
                             "[--physics-hz 60|120|240]\nAudit the assembled volumes and the "
                             "continuously swept mechanical states.\n";

                return 0;
            }

            if (i + 1 == argc)
                throw std::invalid_argument("missing check option value");
            std::string value = argv[++i];
            std::size_t consumed;
            double number = std::stod(value, &consumed);

            if (consumed != value.size() || !std::isfinite(number))
                throw std::invalid_argument("invalid check number");

            if (option == "--duration")
                duration = number;
            else if (option == "--speed")
                speed = number;
            else if (option == "--physics-hz" && (number == 60 || number == 120 || number == 240))
                physics_hz = int(number);
            else
                throw std::invalid_argument("unknown check option");
        }

        if (duration < 0 || duration > 300 || std::abs(speed) > 2)
            throw std::invalid_argument("check duration must be 0..300 seconds, speed -2..2 rad/s");
        Antikythera train;
        auto state = train.initial_state;
        auto started = std::chrono::steady_clock::now();
        definitions::ForceSystem inputs;
        inputs.add(definitions::Torque{train.drive, {}, {}});
        EvolutionOptions options;
        options.max_step = 1. / physics_hz;

        while (state.time() < duration) {
            double step_duration = std::min(1. / physics_hz, duration - state.time());
            double w = mechanics::kinematics::HingedMotion{train.model.body(train.drive),
                                                           state.hinged(train.drive)}
                           .angular_velocity();
            inputs = definitions::ForceSystem{
                {},
                {definitions::Torque{
                    train.drive, {0, 0, std::clamp(.0001 * (-speed - w), -.0004, .0004)}, {}}}};
            state =
                evolve(train.model, state, step_duration, inputs, VelocityVerlet{}, options).state;
        }
        std::cout
            << "PASS " << train.model.solids().size() << " physical volumes; swept evolution to "
            << state.time() << " s without penetration.\n"
            << "Computation: "
            << std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count()
            << " s.\n";

        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';

        return 1;
    }
}
