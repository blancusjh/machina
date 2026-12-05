#include <mechanics/mechanisms/gears.hpp>
#include <mechanics/numerics/evolution.hpp>
#include <iomanip>
#include <iostream>
#include <string>

int main(int argc,char** argv) {
    using namespace mechanics;
    if(argc==2&&(std::string(argv[1])=="--help"||std::string(argv[1])=="-h")) {
        std::cout<<"Usage: mechanics_demo [--demo]\n"
            <<"Run 10 seconds of torque-driven evolution and write CSV to stdout.\n"
            <<"Default: Antikythera. --demo: four-wheel compound train.\n";
        return 0;
    }
    bool demo=argc==2&&std::string(argv[1])=="--demo";
    if(argc>2||(argc==2&&!demo)) {std::cerr<<"Usage: mechanics_demo [--demo]\n";return 2;}
    GearTrain train=demo?demonstration_train():Antikythera{};
    auto s=train.initial_state;
    PhysicalInputs input;input.rotating_torques.resize(train.model.rotating_bodies.size());
    input.rotating_torques[train.drive]=demo?.0001:-.00001;
    std::cout<<"time";
    for(const auto& b:train.model.rotating_bodies) std::cout<<','<<b.name<<"_angle";
    std::cout<<",energy\n"<<std::setprecision(12);
    for(int i=0;i<=600;++i) {
        if(i) s=evolve_step(train.model,s,1./60,input).state;
        std::cout<<s.time;
        for(const auto& b:s.rotating_bodies) std::cout<<','<<b.angle;
        std::cout<<','<<total_energy(train.model,s)<<'\n';
    }
}
