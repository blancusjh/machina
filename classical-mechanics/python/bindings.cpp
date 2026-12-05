#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <mechanics/gears/gears.hpp>
#include <mechanics/physics/constraints/nonpenetration.hpp>
#include <mechanics/physics/definitions/force.hpp>
#include <mechanics/physics/definitions/motion.hpp>
#include <mechanics/physics/evolution/flow.hpp>
#include <mechanics/physics/kinematics/rigid_motion.hpp>
#include <mechanics/physics/laws/collision.hpp>
#include <mechanics/physics/observables/energy.hpp>
#include <mechanics/physics/observables/momentum.hpp>
#include <mechanics/physics/observables/support_reactions.hpp>

namespace py = pybind11;
using namespace mechanics;


#ifdef MECHANICS_ANTIKYTHERA
void bind_antikythera(py::module_ &module);
#endif


PYBIND11_MODULE(classical_mechanics, module) {
    module.doc() =
        "Physical model and state aggregates with interchangeable C++ evolution operators";
    py::register_exception<SolidIntersection>(module, "SolidIntersection");

    py::class_<Vec3>(module, "Vec3")
        .def(py::init<double, double, double>(), py::arg("x") = 0, py::arg("y") = 0,
             py::arg("z") = 0)
        .def_readwrite("x", &Vec3::x)
        .def_readwrite("y", &Vec3::y)
        .def_readwrite("z", &Vec3::z);

    py::class_<Quaternion>(module, "Quaternion")
        .def(py::init<>())
        .def_readwrite("w", &Quaternion::w)
        .def_readwrite("x", &Quaternion::x)
        .def_readwrite("y", &Quaternion::y)
        .def_readwrite("z", &Quaternion::z);

    py::class_<math::ConvexPrism>(module, "ConvexPrism")
        .def(py::init<>())
        .def_readwrite("polygon", &math::ConvexPrism::polygon)
        .def_readwrite("lower", &math::ConvexPrism::lower)
        .def_readwrite("upper", &math::ConvexPrism::upper);

    py::class_<math::Region, std::shared_ptr<math::Region>>(module, "Region")
        .def(py::init<std::vector<math::ConvexPrism>>())
        .def_property_readonly("pieces", &math::Region::pieces);

    py::class_<math::Tensor3>(module, "Tensor3")
        .def(py::init<>())
        .def("__call__", [](const math::Tensor3 &tensor, std::size_t i, std::size_t j) {
            if (i >= 3 || j >= 3)
                throw py::index_error("tensor index");
            return tensor(i, j);
        });

    py::class_<definitions::Particle>(module, "Particle")
        .def(py::init<double, Vec3>())
        .def_property_readonly("mass", &definitions::Particle::mass)
        .def_property_readonly("position", &definitions::Particle::position)
        .def("momentum", &definitions::Particle::momentum)
        .def("angular_momentum", &definitions::Particle::angular_momentum);

    py::class_<definitions::DiscreteMatter>(module, "DiscreteMatter")
        .def(py::init<std::vector<definitions::Particle>>())
        .def_property_readonly("particles", &definitions::DiscreteMatter::particles)
        .def("mass_distribution", &definitions::DiscreteMatter::mass_distribution);

    py::class_<definitions::ContinuousMatter>(module, "ContinuousMatter")
        .def(py::init<math::Region, double>())
        .def_property_readonly("region", &definitions::ContinuousMatter::region)
        .def_property_readonly("density", &definitions::ContinuousMatter::density)
        .def("mass_distribution", &definitions::ContinuousMatter::mass_distribution);

    py::class_<definitions::MassDistribution>(module, "MassDistribution")
        .def_property_readonly("mass", &definitions::MassDistribution::mass)
        .def_property_readonly("centre_of_mass", &definitions::MassDistribution::centre_of_mass)
        .def_property_readonly("inertia", &definitions::MassDistribution::inertia)
        .def("inertia_about", &definitions::MassDistribution::inertia_about);

    py::class_<definitions::Matter>(module, "Matter")
        .def(py::init<std::vector<definitions::Particle>>())
        .def(py::init<definitions::DiscreteMatter>())
        .def(py::init<definitions::ContinuousMatter>())
        .def("mass_distribution", &definitions::Matter::mass_distribution);

    py::class_<definitions::Configuration>(module, "Configuration")
        .def(py::init<Vec3, Quaternion>(), py::arg("position") = Vec3{},
             py::arg("orientation") = Quaternion{})
        .def_property_readonly("position", &definitions::Configuration::position)
        .def_property_readonly("orientation", &definitions::Configuration::orientation);

    py::class_<definitions::QuantityOfMotion>(module, "QuantityOfMotion")
        .def(py::init<Vec3, Vec3>(), py::arg("momentum") = Vec3{},
             py::arg("angular_momentum") = Vec3{})
        .def_property_readonly("momentum", &definitions::QuantityOfMotion::momentum)
        .def_property_readonly("angular_momentum", &definitions::QuantityOfMotion::angular_momentum)
        .def("angular_momentum_about", &definitions::QuantityOfMotion::angular_momentum_about);

    py::class_<Solid>(module, "Solid")
        .def(py::init<std::string, math::RegionShape>(), py::arg("name"), py::arg("shape"))
        .def_property("name", &Solid::name, &Solid::set_name)
        .def_property("shape", &Solid::shape, &Solid::set_shape)
        .def_property("rotor", &Solid::rotor, &Solid::set_rotor)
        .def_property("rigid_body", &Solid::rigid_body, &Solid::set_rigid_body)
        .def_property("carrier", &Solid::carrier, &Solid::set_carrier)
        .def_property("centre", &Solid::centre, &Solid::set_centre)
        .def_property("orbit_offset", &Solid::orbit_offset, &Solid::set_orbit_offset)
        .def_property("frame", &Solid::frame, &Solid::set_frame)
        .def_property("orientation", &Solid::orientation, &Solid::set_orientation)
        .def_property("motion_sign", &Solid::motion_sign, &Solid::set_motion_sign);
    module.def("solid_box", &math::solid_box);
    module.def("solid_ring", &math::solid_ring, py::arg("inner"), py::arg("outer"),
               py::arg("depth"), py::arg("segments") = 64);

    py::class_<CollisionProperties>(module, "CollisionProperties")
        .def(py::init<double>())
        .def_property_readonly("restitution", &CollisionProperties::restitution);

    py::class_<RigidBody>(module, "RigidBody")
        .def(py::init<std::string, double, Vec3>())
        .def(py::init<std::string, definitions::Matter, std::optional<Vec3>>(), py::arg("name"),
             py::arg("matter"), py::arg("reference_point") = std::nullopt)
        .def_property("collision_properties", &RigidBody::collision_properties,
                      &RigidBody::set_collision_properties)
        .def_property_readonly("name", &RigidBody::name)
        .def_property_readonly("mass", &RigidBody::mass)
        .def_property_readonly("principal_inertia", &RigidBody::principal_inertia)
        .def_property_readonly("centre_of_mass", &RigidBody::centre_of_mass)
        .def_property_readonly("reference_point", &RigidBody::reference_point)
        .def("velocity",
             [](const RigidBody &body, const FreeBodyState &state) {
                 return kinematics::RigidMotion{body, state}.velocity();
             })
        .def("angular_velocity",
             [](const RigidBody &body, const FreeBodyState &state) {
                 return kinematics::RigidMotion{body, state}.angular_velocity();
             })
        .def("angular_velocity",
             [](const RigidBody &body, const HingedBodyState &state) {
                 return kinematics::HingedMotion{body, state}.angular_velocity();
             })
        .def("point_position",
             [](const RigidBody &body, const FreeBodyState &state, Vec3 material_point) {
                 return kinematics::RigidPlacement{body, state.configuration()}.point_position(
                     material_point);
             })
        .def("point_velocity",
             [](const RigidBody &body, const FreeBodyState &state, Vec3 material_point) {
                 return kinematics::RigidMotion{body, state}.point_velocity(material_point);
             });


    py::class_<constraints::Hinge>(module, "Hinge")
        .def(py::init<BodyId, BodyId, Vec3, Vec3>())
        .def_property_readonly("body", &constraints::Hinge::body)
        .def_property_readonly("support", &constraints::Hinge::support)
        .def_property_readonly("point", &constraints::Hinge::point)
        .def_property_readonly("axis", &constraints::Hinge::axis);

    py::class_<UniformGravity>(module, "UniformGravity")
        .def(py::init<Vec3>())
        .def_property_readonly("acceleration", &UniformGravity::acceleration);

    py::class_<TorsionalSpring>(module, "TorsionalSpring")
        .def(py::init<BodyId, BodyId, double, double>())
        .def_property_readonly("body", &TorsionalSpring::body)
        .def_property_readonly("reference", &TorsionalSpring::reference)
        .def_property_readonly("stiffness", &TorsionalSpring::stiffness)
        .def_property_readonly("rest_angle", &TorsionalSpring::rest_angle);

    py::class_<ViscousBearing>(module, "ViscousBearing")
        .def(py::init<BodyId, double, BodyId>())
        .def_property_readonly("body", &ViscousBearing::body)
        .def_property_readonly("coefficient", &ViscousBearing::coefficient)
        .def_property_readonly("reference", &ViscousBearing::reference);

    py::class_<IdealGearMesh>(module, "IdealGearMesh")
        .def(py::init<BodyId, BodyId, BodyId, double, double, double>())
        .def_property_readonly("first", &IdealGearMesh::first)
        .def_property_readonly("second", &IdealGearMesh::second)
        .def_property_readonly("carrier", &IdealGearMesh::carrier)
        .def_property_readonly("first_radius", &IdealGearMesh::first_radius)
        .def_property_readonly("second_radius", &IdealGearMesh::second_radius)
        .def_property_readonly("rolling_constant", &IdealGearMesh::rolling_constant);

    py::class_<AngularStop>(module, "AngularStop")
        .def(py::init<BodyId, double, double, BodyId>())
        .def_property_readonly("body", &AngularStop::body)
        .def_property_readonly("lower", &AngularStop::lower)
        .def_property_readonly("upper", &AngularStop::upper)
        .def_property_readonly("reference", &AngularStop::reference);

    py::class_<PinAndSlot>(module, "PinAndSlot")
        .def(py::init<BodyId, BodyId, BodyId, double, double, double>())
        .def_property_readonly("pin", &PinAndSlot::pin)
        .def_property_readonly("slot", &PinAndSlot::slot)
        .def_property_readonly("carrier", &PinAndSlot::carrier)
        .def_property_readonly("pin_radius", &PinAndSlot::pin_radius)
        .def_property_readonly("centre_distance", &PinAndSlot::centre_distance)
        .def_property_readonly("offset_direction", &PinAndSlot::offset_direction);

    py::class_<PhysicalModel>(module, "PhysicalModel")
        .def(py::init<RigidBody>())
        .def("frame", &PhysicalModel::frame)
        .def("add_body", &PhysicalModel::add_body)
        .def_property_readonly("bodies", &PhysicalModel::bodies)
        .def_property_readonly("hinges",
                               [](const PhysicalModel &model) {
                                   return model.hinges();
                               })
        .def("add_hinge", &PhysicalModel::add_hinge)
        .def("set_body_collision_properties", &PhysicalModel::set_body_collision_properties)
        .def("hinge_inertia", &PhysicalModel::hinge_inertia)
        .def("angular_velocities", &PhysicalModel::angular_velocities)
        .def("angular_momenta", &PhysicalModel::angular_momenta)
        .def("configuration", &PhysicalModel::configuration)
        .def("quantity_of_motion", &PhysicalModel::quantity_of_motion)
        .def("body", py::overload_cast<BodyId>(&PhysicalModel::body, py::const_),
             py::return_value_policy::reference_internal)
        .def_property("gravity", &PhysicalModel::gravity, &PhysicalModel::set_gravity)
        .def_property("springs", &PhysicalModel::springs, &PhysicalModel::set_springs)
        .def_property("bearings", &PhysicalModel::bearings, &PhysicalModel::set_bearings)
        .def_property("gear_meshes", &PhysicalModel::gear_meshes, &PhysicalModel::set_gear_meshes)
        .def_property("angular_stops", &PhysicalModel::angular_stops,
                      &PhysicalModel::set_angular_stops)
        .def_property("pin_and_slots", &PhysicalModel::pin_and_slots,
                      &PhysicalModel::set_pin_and_slots)
        .def_property("solids", &PhysicalModel::solids, &PhysicalModel::set_solids);

    py::class_<FreeBodyState>(module, "FreeBodyState")
        .def(py::init<>())
        .def(py::init<definitions::Configuration, definitions::QuantityOfMotion>())
        .def(py::init<Vec3, Quaternion, Vec3, Vec3>())
        .def_property("position", &FreeBodyState::position, &FreeBodyState::set_position)
        .def_property("orientation", &FreeBodyState::orientation, &FreeBodyState::set_orientation)
        .def_property("momentum", &FreeBodyState::momentum, &FreeBodyState::set_momentum)
        .def_property("angular_momentum", &FreeBodyState::angular_momentum,
                      &FreeBodyState::set_angular_momentum);

    py::class_<HingedBodyState>(module, "HingedBodyState")
        .def(py::init<double, double>(), py::arg("angle") = 0, py::arg("angular_momentum") = 0)
        .def_property("angle", &HingedBodyState::angle, &HingedBodyState::set_angle)
        .def_property("angular_momentum", &HingedBodyState::angular_momentum,
                      &HingedBodyState::set_angular_momentum);

    py::class_<RestingBodyState>(module, "RestingBodyState").def(py::init<>());

    py::class_<PhysicalState>(module, "PhysicalState")
        .def(py::init<std::vector<BodyState>, double>(),
             py::arg("bodies") = std::vector<BodyState>{RestingBodyState{}}, py::arg("time") = 0)
        .def_property("time", &PhysicalState::time, &PhysicalState::set_time)
        .def_property_readonly("bodies", &PhysicalState::bodies)
        .def("add_body", &PhysicalState::add_body)
        .def("free", py::overload_cast<BodyId>(&PhysicalState::free),
             py::return_value_policy::reference_internal)
        .def("hinged", py::overload_cast<BodyId>(&PhysicalState::hinged),
             py::return_value_policy::reference_internal);

    py::class_<math::Line>(module, "Line")
        .def(py::init<Vec3, Vec3>())
        .def_property_readonly("point", &math::Line::point)
        .def_property_readonly("direction", &math::Line::direction);

    py::class_<definitions::Force>(module, "Force")
        .def(py::init<BodyId, Vec3, Vec3>())
        .def_property_readonly("body", &definitions::Force::body)
        .def_property_readonly("vector", &definitions::Force::vector)
        .def_property_readonly("point_of_application", &definitions::Force::point_of_application)
        .def_property_readonly("magnitude", &definitions::Force::magnitude)
        .def("line_of_action", &definitions::Force::line_of_action)
        .def("torque_about", py::overload_cast<Vec3>(&definitions::Force::torque_about, py::const_))
        .def("torque_about",
             py::overload_cast<const math::Line &>(&definitions::Force::torque_about, py::const_));

    py::class_<definitions::Torque>(module, "Torque")
        .def(py::init<BodyId, Vec3, Vec3>())
        .def_property_readonly("body", &definitions::Torque::body)
        .def_property_readonly("vector", &definitions::Torque::vector)
        .def_property_readonly("reference_point", &definitions::Torque::reference_point)
        .def_property_readonly("magnitude", &definitions::Torque::magnitude)
        .def("about", &definitions::Torque::about, py::arg("reference_point"),
             py::arg("resultant_force") = Vec3{});

    py::class_<definitions::ForceSystem>(module, "ForceSystem")
        .def(py::init<std::vector<definitions::Force>, std::vector<definitions::Torque>>(),
             py::arg("forces") = std::vector<definitions::Force>{},
             py::arg("torques") = std::vector<definitions::Torque>{})
        .def_property_readonly("forces", &definitions::ForceSystem::forces)
        .def_property_readonly("torques", &definitions::ForceSystem::torques)
        .def("add", py::overload_cast<definitions::Force>(&definitions::ForceSystem::add))
        .def("add", py::overload_cast<definitions::Torque>(&definitions::ForceSystem::add));

    py::class_<definitions::Forces>(module, "Forces")
        .def(py::init<definitions::ForceSystem, definitions::ForceSystem,
                      definitions::ForceSystem>(),
             py::arg("interaction") = definitions::ForceSystem{},
             py::arg("reaction") = definitions::ForceSystem{},
             py::arg("external") = definitions::ForceSystem{})
        .def_property_readonly("interaction", &definitions::Forces::interaction)
        .def_property_readonly("reaction", &definitions::Forces::reaction)
        .def_property_readonly("external", &definitions::Forces::external);

    py::class_<EvolutionOptions>(module, "EvolutionOptions")
        .def(py::init<>())
        .def_readwrite("max_step", &EvolutionOptions::max_step)
        .def_readwrite("constraint_displacement_tolerance",
                       &EvolutionOptions::constraint_displacement_tolerance)
        .def_readwrite("constraint_velocity_tolerance",
                       &EvolutionOptions::constraint_velocity_tolerance)
        .def_readwrite("angular_stop_gap_tolerance", &EvolutionOptions::angular_stop_gap_tolerance)
        .def_readwrite("max_projection_iterations", &EvolutionOptions::max_projection_iterations)
        .def_readwrite("max_substeps", &EvolutionOptions::max_substeps)
        .def_readwrite("max_contact_iterations", &EvolutionOptions::max_contact_iterations);

    py::class_<VelocityVerlet>(module, "VelocityVerlet").def(py::init<>());

    py::class_<SymplecticEuler>(module, "SymplecticEuler").def(py::init<>());

    py::class_<evolution::BodyImpulse>(module, "BodyImpulse")
        .def_readonly("momentum", &evolution::BodyImpulse::momentum)
        .def_readonly("angular_momentum", &evolution::BodyImpulse::angular_momentum);

    py::class_<evolution::SupportImpulses>(module, "SupportImpulses")
        .def_readonly("interaction", &evolution::SupportImpulses::interaction)
        .def_readonly("reaction", &evolution::SupportImpulses::reaction)
        .def_readonly("external", &evolution::SupportImpulses::external);

    py::class_<EvolutionDiagnostics>(module, "EvolutionDiagnostics")
        .def_readonly("duration", &EvolutionDiagnostics::duration)
        .def_readonly("support_impulses", &EvolutionDiagnostics::support_impulses)
        .def_readonly("substeps", &EvolutionDiagnostics::substeps)
        .def_readonly("impacts", &EvolutionDiagnostics::impacts)
        .def_readonly("constraint_residual", &EvolutionDiagnostics::constraint_residual)
        .def_readonly("contact_energy_loss", &EvolutionDiagnostics::contact_energy_loss);

    py::class_<EvolutionResult>(module, "EvolutionResult")
        .def_readonly("state", &EvolutionResult::state)
        .def_readonly("diagnostics", &EvolutionResult::diagnostics);

    py::class_<Gear>(module, "Gear")
        .def(py::init<std::string, BodyId, unsigned, double, double, double, Vec3, double,
                      unsigned>(),
             py::arg("name"), py::arg("body"), py::arg("teeth"), py::arg("module"),
             py::arg("thickness"), py::arg("density"), py::arg("centre"),
             py::arg("tooth_orientation") = 0, py::arg("spokes") = 0)
        .def_readwrite("name", &Gear::name)
        .def_readwrite("body", &Gear::body)
        .def_readwrite("teeth", &Gear::teeth)
        .def_readwrite("module", &Gear::module)
        .def_readwrite("thickness", &Gear::thickness)
        .def_readwrite("density", &Gear::density)
        .def_readwrite("centre", &Gear::centre)
        .def_readwrite("tooth_orientation", &Gear::tooth_orientation)
        .def_readwrite("spokes", &Gear::spokes)
        .def_readwrite("pressure_angle", &Gear::pressure_angle)
        .def_readwrite("backlash_fraction", &Gear::backlash_fraction)
        .def_readwrite("bore_radius", &Gear::bore_radius)
        .def_readwrite("hub_extension", &Gear::hub_extension)
        .def_property_readonly("pitch_radius", &Gear::pitch_radius);

    py::class_<ArborMount>(module, "ArborMount")
        .def(py::init<>())
        .def_readwrite("body", &ArborMount::body)
        .def_readwrite("centre", &ArborMount::centre)
        .def_readwrite("carrier", &ArborMount::carrier)
        .def_readwrite("local", &ArborMount::local);

    py::class_<GearTrain>(module, "GearTrain")
        .def(py::init<PhysicalModel, PhysicalState>(), py::arg("model"), py::arg("initial_state"))
        .def_readwrite("model", &GearTrain::model)
        .def_readwrite("initial_state", &GearTrain::initial_state)
        .def_readwrite("gears", &GearTrain::gears)
        .def_readwrite("drive", &GearTrain::drive)
        .def_readwrite("mounts", &GearTrain::mounts);

#ifdef MECHANICS_ANTIKYTHERA
    bind_antikythera(module);
#endif
    module.def("demonstration_train", &demonstration_train, py::arg("material_density"));
    module.def("gravitational_force", &interactions::gravitational_force);
    module.def("spring_deformation", &interactions::spring_deformation);
    module.def("spring_torque", &interactions::spring_torque);
    module.def("bearing_torque", &interactions::bearing_torque);
    module.def("separation_speed", &laws::separation_speed);
    module.def("total_energy", &total_energy);
    module.def("kinetic_energy", &kinetic_energy);
    module.def("potential_energy", &potential_energy);
    module.def("momentum",
               py::overload_cast<const PhysicalModel &, const PhysicalState &>(&momentum));
    module.def("angular_momentum", &angular_momentum);
    module.def("evolve",
               py::overload_cast<const PhysicalModel &, const PhysicalState &, double,
                                 const definitions::ForceSystem &, VelocityVerlet,
                                 const EvolutionOptions &>(&evolve),
               py::arg("model"), py::arg("state"), py::arg("duration"),
               py::arg("external") = definitions::ForceSystem{},
               py::arg("method") = VelocityVerlet{}, py::arg("options") = EvolutionOptions{},
               py::call_guard<py::gil_scoped_release>());
    module.def("evolve",
               py::overload_cast<const PhysicalModel &, const PhysicalState &, double,
                                 const definitions::ForceSystem &, SymplecticEuler,
                                 const EvolutionOptions &>(&evolve),
               py::arg("model"), py::arg("state"), py::arg("duration"), py::arg("external"),
               py::arg("method"), py::arg("options") = EvolutionOptions{},
               py::call_guard<py::gil_scoped_release>());
}
