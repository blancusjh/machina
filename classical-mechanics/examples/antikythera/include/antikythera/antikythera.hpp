#pragma once

#include <mechanics/gears/assembly.hpp>

namespace mechanics::examples {

struct Dial {
    std::string name;
    BodyId body{};
    int sign{1};
};


// Material hand types with different volumes and attachment dimensions.
enum class PointerKind { solar, lunar, rear_long, rear_short };


struct PointerAssembly {
    std::string name;
    BodyId body{};
    PointerKind kind{};
    double axial_position{};
    double shaft_lower{}, shaft_upper{};
    bool front{};
};


struct Specification : GearTrainSpecification {
    using GearTrainSpecification::GearTrainSpecification;
    std::vector<Dial> dials;
    std::vector<PointerAssembly> pointers;
};


struct Antikythera : GearTrain {
    Antikythera();
    explicit Antikythera(GearTrain train) : GearTrain(std::move(train)) {}
    std::vector<Dial> dials;
    std::vector<PointerAssembly> pointers;
};


std::vector<Solid> assembly_solids(Specification &specification);


std::vector<math::RoundBore> cover_bores(const Antikythera &train,
                                         const std::map<BodyId, gears::ShaftGeometry> &shafts,
                                         bool front);

}

namespace mechanics {

using examples::Antikythera;
using examples::Dial;
using examples::PointerKind;
using examples::PointerAssembly;
using examples::cover_bores;

}
