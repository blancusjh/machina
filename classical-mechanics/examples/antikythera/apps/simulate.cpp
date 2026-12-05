#include <iomanip>
#include <iostream>
#include <string>

#include <antikythera/antikythera.hpp>
#include <mechanics/gears/gears.hpp>
#include <mechanics/physics/definitions/force.hpp>
#include <mechanics/physics/evolution/flow.hpp>
#include <mechanics/physics/observables/energy.hpp>

int main(int argc, char **argv) {
    using namespace mechanics;
    try {
        if (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
            std::cout << "Usage: mechanics_demo [--demo]\n"
                      << "Run 10 seconds of torque-driven evolution and write CSV to stdout.\n"
                      << "Default: Antikythera. --demo: four-wheel compound train.\n";

            return 0;
        }
        bool demo = argc == 2 && std::string(argv[1]) == "--demo";

        if (argc > 2 || (argc == 2 && !demo)) {
            std::cerr << "Usage: mechanics_demo [--demo]\n";

            return 2;
        }
        constexpr double benchmark_bronze_density = 8700; // kg/m^3
        GearTrain train = demo ? demonstration_train(benchmark_bronze_density) : Antikythera{};
        auto state = train.initial_state;
        definitions::ForceSystem inputs;
        inputs.add(definitions::Torque{train.drive, {0, 0, demo ? .0001 : -.00001}, {}});
        std::cout << "time";

        for (BodyId body : train.model.hinged_body_ids())
            std::cout << ',' << train.model.body(body).name() << "_angle";
        std::cout << ",energy\n" << std::setprecision(12);

        for (int frame_index = 0; frame_index <= 600; ++frame_index) {
            if (frame_index)
                state = evolve(train.model, state, 1. / 60, inputs).state;
            std::cout << state.time();

            for (BodyId body : train.model.hinged_body_ids())
                std::cout << ',' << state.hinged(body).angle();
            std::cout << ',' << total_energy(train.model, state) << '\n';
        }
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';

        return 1;
    }
}
