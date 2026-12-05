#include <mechanics/mechanisms/gears.hpp>
#include <mechanics/mechanisms/astronomy.hpp>
#include <mechanics/numerics/evolution.hpp>
#include <mechanics/physics/laws.hpp>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py=pybind11;
using namespace mechanics;
PYBIND11_MODULE(classical_mechanics,m) {
    m.doc()="Physical model and state aggregates with interchangeable C++ evolution operators";
    py::class_<Vec3>(m,"Vec3").def(py::init<double,double,double>(),py::arg("x")=0,py::arg("y")=0,py::arg("z")=0)
        .def_readwrite("x",&Vec3::x).def_readwrite("y",&Vec3::y).def_readwrite("z",&Vec3::z);
    py::class_<Quaternion>(m,"Quaternion").def(py::init<>())
        .def_readwrite("w",&Quaternion::w).def_readwrite("x",&Quaternion::x)
        .def_readwrite("y",&Quaternion::y).def_readwrite("z",&Quaternion::z);
    py::class_<RigidBody>(m,"RigidBody").def(py::init<>())
        .def_readwrite("name",&RigidBody::name).def_readwrite("mass",&RigidBody::mass)
        .def_readwrite("principal_inertia",&RigidBody::principal_inertia);
    py::class_<RotatingBody>(m,"RotatingBody").def(py::init<>())
        .def_readwrite("name",&RotatingBody::name).def_readwrite("inertia",&RotatingBody::inertia);
    py::class_<UniformGravity>(m,"UniformGravity").def(py::init<>()).def_readwrite("acceleration",&UniformGravity::acceleration);
    py::class_<TorsionalSpring>(m,"TorsionalSpring").def(py::init<>())
        .def_readwrite("body",&TorsionalSpring::body).def_readwrite("reference",&TorsionalSpring::reference)
        .def_readwrite("stiffness",&TorsionalSpring::stiffness).def_readwrite("rest_angle",&TorsionalSpring::rest_angle);
    py::class_<ViscousBearing>(m,"ViscousBearing").def(py::init<>())
        .def_readwrite("body",&ViscousBearing::body).def_readwrite("coefficient",&ViscousBearing::coefficient);
    py::class_<IdealGearMesh>(m,"IdealGearMesh").def(py::init<>())
        .def_readwrite("first",&IdealGearMesh::first).def_readwrite("second",&IdealGearMesh::second)
        .def_readwrite("carrier",&IdealGearMesh::carrier).def_readwrite("first_radius",&IdealGearMesh::first_radius)
        .def_readwrite("second_radius",&IdealGearMesh::second_radius).def_readwrite("rolling_constant",&IdealGearMesh::rolling_constant);
    py::class_<AngularStop>(m,"AngularStop").def(py::init<>())
        .def_readwrite("body",&AngularStop::body).def_readwrite("lower",&AngularStop::lower)
        .def_readwrite("upper",&AngularStop::upper).def_readwrite("restitution",&AngularStop::restitution);
    py::class_<PinAndSlot>(m,"PinAndSlot").def(py::init<>())
        .def_readwrite("pin",&PinAndSlot::pin).def_readwrite("slot",&PinAndSlot::slot)
        .def_readwrite("carrier",&PinAndSlot::carrier).def_readwrite("pin_radius",&PinAndSlot::pin_radius)
        .def_readwrite("centre_distance",&PinAndSlot::centre_distance).def_readwrite("offset_direction",&PinAndSlot::offset_direction);
    py::class_<PhysicalModel>(m,"PhysicalModel").def(py::init<>())
        .def_readwrite("rigid_bodies",&PhysicalModel::rigid_bodies).def_readwrite("rotating_bodies",&PhysicalModel::rotating_bodies)
        .def_readwrite("gravity",&PhysicalModel::gravity).def_readwrite("springs",&PhysicalModel::springs)
        .def_readwrite("bearings",&PhysicalModel::bearings).def_readwrite("gear_meshes",&PhysicalModel::gear_meshes)
        .def_readwrite("angular_stops",&PhysicalModel::angular_stops)
        .def_readwrite("pin_and_slots",&PhysicalModel::pin_and_slots);
    py::class_<RigidBodyState>(m,"RigidBodyState").def(py::init<>())
        .def_readwrite("position",&RigidBodyState::position).def_readwrite("orientation",&RigidBodyState::orientation)
        .def_readwrite("linear_momentum",&RigidBodyState::linear_momentum).def_readwrite("angular_momentum",&RigidBodyState::angular_momentum);
    py::class_<RotatingBodyState>(m,"RotatingBodyState").def(py::init<>())
        .def_readwrite("angle",&RotatingBodyState::angle).def_readwrite("angular_momentum",&RotatingBodyState::angular_momentum);
    py::class_<PhysicalState>(m,"PhysicalState").def(py::init<>())
        .def_readwrite("time",&PhysicalState::time).def_readwrite("rigid_bodies",&PhysicalState::rigid_bodies)
        .def_readwrite("rotating_bodies",&PhysicalState::rotating_bodies);
    py::class_<PhysicalInputs>(m,"PhysicalInputs").def(py::init<>())
        .def_readwrite("forces",&PhysicalInputs::forces).def_readwrite("torques",&PhysicalInputs::torques)
        .def_readwrite("rotating_torques",&PhysicalInputs::rotating_torques);
    py::class_<EvolutionOptions>(m,"EvolutionOptions").def(py::init<>())
        .def_readwrite("max_step",&EvolutionOptions::max_step).def_readwrite("constraint_tolerance",&EvolutionOptions::constraint_tolerance)
        .def_readwrite("max_projection_iterations",&EvolutionOptions::max_projection_iterations)
        .def_readwrite("max_substeps",&EvolutionOptions::max_substeps).def_readwrite("max_contact_iterations",&EvolutionOptions::max_contact_iterations);
    py::class_<VelocityVerlet>(m,"VelocityVerlet").def(py::init<>());
    py::class_<SymplecticEuler>(m,"SymplecticEuler").def(py::init<>());
    py::class_<EvolutionDiagnostics>(m,"EvolutionDiagnostics")
        .def_readonly("substeps",&EvolutionDiagnostics::substeps).def_readonly("impacts",&EvolutionDiagnostics::impacts)
        .def_readonly("constraint_residual",&EvolutionDiagnostics::constraint_residual)
        .def_readonly("contact_energy_loss",&EvolutionDiagnostics::contact_energy_loss);
    py::class_<EvolutionResult>(m,"EvolutionResult").def_readonly("state",&EvolutionResult::state)
        .def_readonly("diagnostics",&EvolutionResult::diagnostics);
    py::class_<Gear>(m,"Gear").def(py::init<>())
        .def_readwrite("name",&Gear::name).def_readwrite("body",&Gear::body).def_readwrite("teeth",&Gear::teeth)
        .def_readwrite("module",&Gear::module).def_readwrite("thickness",&Gear::thickness)
        .def_readwrite("density",&Gear::density).def_readwrite("centre",&Gear::centre)
        .def_readwrite("tooth_orientation",&Gear::tooth_orientation)
        .def_property_readonly("pitch_radius",&Gear::pitch_radius)
        .def_property_readonly("mass",&Gear::mass).def_property_readonly("inertia",&Gear::inertia);
    py::class_<Dial>(m,"Dial").def(py::init<>()).def_readwrite("name",&Dial::name)
        .def_readwrite("body",&Dial::body).def_readwrite("sign",&Dial::sign);
    py::class_<ArborMount>(m,"ArborMount").def(py::init<>()).def_readwrite("body",&ArborMount::body)
        .def_readwrite("centre",&ArborMount::centre).def_readwrite("carrier",&ArborMount::carrier).def_readwrite("local",&ArborMount::local);
    py::class_<GearTrain>(m,"GearTrain").def(py::init<>())
        .def_readwrite("model",&GearTrain::model).def_readwrite("initial_state",&GearTrain::initial_state)
        .def_readwrite("gears",&GearTrain::gears).def_readwrite("drive",&GearTrain::drive)
        .def_readwrite("dials",&GearTrain::dials).def_readwrite("mounts",&GearTrain::mounts);
    py::class_<Antikythera,GearTrain>(m,"Antikythera").def(py::init<>());
    py::enum_<LunarPhase>(m,"LunarPhase")
        .value("New",LunarPhase::New)
        .value("WaxingCrescent",LunarPhase::WaxingCrescent)
        .value("FirstQuarter",LunarPhase::FirstQuarter)
        .value("WaxingGibbous",LunarPhase::WaxingGibbous)
        .value("Full",LunarPhase::Full)
        .value("WaningGibbous",LunarPhase::WaningGibbous)
        .value("LastQuarter",LunarPhase::LastQuarter)
        .value("WaningCrescent",LunarPhase::WaningCrescent);
    py::class_<AstronomicalReading>(m,"AstronomicalReading")
        .def_readonly("calendar_days",&AstronomicalReading::calendar_days)
        .def_readonly("solar_longitude",&AstronomicalReading::solar_longitude)
        .def_readonly("lunar_longitude",&AstronomicalReading::lunar_longitude)
        .def_readonly("phase_turn",&AstronomicalReading::phase_turn)
        .def_readonly("illuminated_fraction",&AstronomicalReading::illuminated_fraction)
        .def_readonly("phase",&AstronomicalReading::phase)
        .def_readonly("egyptian_month",&AstronomicalReading::egyptian_month)
        .def_readonly("egyptian_day",&AstronomicalReading::egyptian_day)
        .def_readonly("solar_sign",&AstronomicalReading::solar_sign)
        .def_readonly("lunar_sign",&AstronomicalReading::lunar_sign)
        .def_readonly("metonic_cell",&AstronomicalReading::metonic_cell)
        .def_readonly("metonic_year",&AstronomicalReading::metonic_year)
        .def_readonly("metonic_month",&AstronomicalReading::metonic_month)
        .def_readonly("saros_cell",&AstronomicalReading::saros_cell)
        .def_readonly("games_year",&AstronomicalReading::games_year)
        .def_readonly("callippic_quarter",&AstronomicalReading::callippic_quarter)
        .def_readonly("exeligmos_hours",&AstronomicalReading::exeligmos_hours)
        .def_readonly("solar_eclipse_cell",&AstronomicalReading::solar_eclipse_cell)
        .def_readonly("lunar_eclipse_cell",&AstronomicalReading::lunar_eclipse_cell)
        .def_readonly("lunar_speed_departure",&AstronomicalReading::lunar_speed_departure);
    m.def("read_astronomy",&read_astronomy);
    m.def("dial_turns",&dial_turns);
    m.def("lunar_phase_name",&lunar_phase_name);
    m.def("demonstration_train",&demonstration_train);
    m.def("validate_model",&validate_model); m.def("validate_state",&validate_state);
    m.def("gravitational_force",&gravitational_force); m.def("spring_deformation",&spring_deformation);
    m.def("spring_torque",&spring_torque); m.def("bearing_torque",&bearing_torque); m.def("rebound_speed",&rebound_speed);
    m.def("total_energy",&total_energy); m.def("kinetic_energy",&kinetic_energy); m.def("potential_energy",&potential_energy);
    m.def("angular_velocity",py::overload_cast<const RotatingBody&,const RotatingBodyState&>(&angular_velocity));
    m.def("angular_velocity",py::overload_cast<const RigidBody&,const RigidBodyState&>(&angular_velocity));
    m.def("linear_momentum",&linear_momentum); m.def("angular_momentum",&angular_momentum);
    m.def("evolve_step",py::overload_cast<const PhysicalModel&,const PhysicalState&,double,const PhysicalInputs&,VelocityVerlet,const EvolutionOptions&>(&evolve_step),
        py::arg("model"),py::arg("state"),py::arg("dt"),py::arg("inputs")=PhysicalInputs{},
        py::arg("integrator")=VelocityVerlet{},py::arg("options")=EvolutionOptions{},py::call_guard<py::gil_scoped_release>());
    m.def("evolve_step",py::overload_cast<const PhysicalModel&,const PhysicalState&,double,const PhysicalInputs&,SymplecticEuler,const EvolutionOptions&>(&evolve_step),
        py::arg("model"),py::arg("state"),py::arg("dt"),py::arg("inputs"),
        py::arg("integrator"),py::arg("options")=EvolutionOptions{},py::call_guard<py::gil_scoped_release>());
}
