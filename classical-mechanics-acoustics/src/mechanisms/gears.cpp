#include <mechanics/mechanisms/gears.hpp>
#include <numbers>

namespace mechanics {
#include "antikythera.inc"
double Gear::mass() const { return density*std::numbers::pi*pitch_radius()*pitch_radius()*thickness; }
double Gear::inertia() const { return mass()*pitch_radius()*pitch_radius()/2; }
GearTrain demonstration_train() {
    GearTrain t;
    t.gears={{"Input 24",0,24,.002,.004,8700,{-.085,.020,0}},
             {"Intermediate 48",1,48,.002,.004,8700,{-.013,.020,0}},
             {"Compound 12",1,12,.002,.006,8700,{-.013,.020,.012}},
             {"Output 36",2,36,.002,.004,8700,{.035,.020,.012}}};
    t.model.rotating_bodies={{"Input shaft",t.gears[0].inertia()},
                            {"Compound shaft",t.gears[1].inertia()+t.gears[2].inertia()},
                            {"Output shaft",t.gears[3].inertia()}};
    t.gears[1].tooth_orientation=std::numbers::pi/t.gears[1].teeth;
    t.gears[3].tooth_orientation=std::numbers::pi/t.gears[3].teeth;
    t.model.gear_meshes={{0,1,{},.024,.048,0},{1,2,{},.012,.036,0}};
    // Initial motion satisfies both rolling relations. No scripted trajectories.
    t.initial_state.rotating_bodies={{0,t.model.rotating_bodies[0].inertia*2},
        {0,-t.model.rotating_bodies[1].inertia}, {0,t.model.rotating_bodies[2].inertia/3}};
    return t;
}
}
