#pragma once

#include <map>

#include <mechanics/physics/kinematics/rigid_motion.hpp>
#include <mechanics/physics/model.hpp>

namespace mechanics::gears {

struct Gear {
    Gear(std::string name, BodyId body, unsigned teeth, double module, double thickness,
         double density, Vec3 centre, double tooth_orientation = 0, unsigned spokes = 0);
    std::string name;
    BodyId body{};
    unsigned teeth{24};
    double module{0.002}; // metres
    double thickness{0.004};
    double density; // kg/m^3, declared by the mechanism specification
    Vec3 centre;
    double tooth_orientation{};
    unsigned spokes{};
    double pressure_angle{0.4363323129985824}; // 25 degrees; avoids undercut for z>=12
    double backlash_fraction{.04};             // clearance as a fraction of module
    double bore_radius{};                      // zero uses the default arbor bore
    double hub_extension{.00016};              // spoked-wheel hub protrusion on each face


    double pitch_radius() const { return module * teeth / 2; }


    std::vector<Vec3> outline() const;


    math::RegionShape solid_shape() const;
};


struct GearPair {
    Gear first, second;
    IdealGearMesh mesh;
};


using ArborMount = kinematics::PointAttachment;


// Rolling compatibility constructed from the wheels' pitch geometry and initial angles.
IdealGearMesh gear_mesh(const Gear &gear_a, const Gear &gear_b, BodyId carrier, double angle_a = 0,
                        double angle_b = 0, double carrier_angle = 0);


// Continuously rotating radial slot, constructed from its two arbor locations.
PinAndSlot pin_and_slot(const ArborMount &pin, const ArborMount &slot, double pin_radius);


struct ShaftAttachment {
    BodyId body{};
    double lower{}, upper{};
};


// Assembly data: geometry and material declarations, before any physical body exists.
struct GearTrainSpecification {
    explicit GearTrainSpecification(double material_density) : density(material_density) {}
    double density;
    std::vector<std::string> body_names{"frame"};
    std::vector<constraints::Hinge> hinges;
    std::vector<IdealGearMesh> gear_meshes;
    std::vector<PinAndSlot> pin_and_slots;
    std::vector<Gear> gears;
    std::map<BodyId, ArborMount> mounts;
    std::vector<ShaftAttachment> shaft_attachments;
    bool include_arbor_solids{};
    std::optional<math::Region> frame_region;
    BodyId drive{};
};


struct GearTrain {
    GearTrain(PhysicalModel model, PhysicalState initial_state, std::vector<Gear> gears = {},
              std::map<BodyId, ArborMount> mounts = {},
              std::vector<ShaftAttachment> shaft_attachments = {}, BodyId drive = 0)
        : model(std::move(model)), initial_state(std::move(initial_state)), gears(std::move(gears)),
          mounts(std::move(mounts)), shaft_attachments(std::move(shaft_attachments)), drive(drive) {
    }

    PhysicalModel model;
    PhysicalState initial_state;
    std::vector<Gear> gears;
    std::map<BodyId, ArborMount> mounts;
    std::vector<ShaftAttachment> shaft_attachments;
    BodyId drive{};
};


GearTrain assemble_train(GearTrainSpecification specification, std::vector<Solid> solids);


GearTrain assemble_train(GearTrainSpecification specification);


// A four-wheel compound train of one material, used as a small benchmark.
GearTrain demonstration_train(double material_density);


std::vector<Solid> assembly_solids(GearTrainSpecification &);
}

namespace mechanics {

using gears::Gear;
using gears::GearPair;
using gears::ArborMount;
using gears::ShaftAttachment;
using gears::GearTrain;
using gears::demonstration_train;
using gears::assemble_train;
using gears::GearTrainSpecification;
}
