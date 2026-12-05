#pragma once
#include <mechanics/physics/model.hpp>

namespace mechanics {
struct Gear {
    std::string name;
    BodyId body{};
    unsigned teeth{24};
    double module{0.002}; // metres
    double thickness{0.004};
    double density{8700};
    Vec3 centre;
    double tooth_orientation{}; // first tooth's azimuth in the body frame, rad
    double pitch_radius() const { return module*teeth/2; }
    // Solid disk approximation, explicitly independent of decorative spokes.
    double mass() const;
    double inertia() const;
};
struct GearPair { Gear first,second; IdealGearMesh interaction; };
struct ArborMount { BodyId body{}; Vec3 centre; std::optional<BodyId> carrier; Vec3 local; };
struct Dial { std::string name; BodyId body{}; int sign{1}; };
struct GearTrain {
    PhysicalModel model;
    PhysicalState initial_state;
    std::vector<Gear> gears;
    std::vector<ArborMount> mounts;
    std::vector<Dial> dials;
    BodyId drive{};
};
// A model object assembled from the reference's physical specification.
struct Antikythera : GearTrain { Antikythera(); };
GearTrain demonstration_train();
}
