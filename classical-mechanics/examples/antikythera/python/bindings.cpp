#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <antikythera/antikythera.hpp>
#include <antikythera/astronomy.hpp>

namespace py = pybind11;
using namespace mechanics;

void bind_antikythera(py::module_ &module) {
    py::class_<Dial>(module, "Dial")
        .def(py::init<>())
        .def_readwrite("name", &Dial::name)
        .def_readwrite("body", &Dial::body)
        .def_readwrite("sign", &Dial::sign);

    py::enum_<PointerKind>(module, "PointerKind")
        .value("solar", PointerKind::solar)
        .value("lunar", PointerKind::lunar)
        .value("rear_long", PointerKind::rear_long)
        .value("rear_short", PointerKind::rear_short);

    py::class_<PointerAssembly>(module, "PointerAssembly")
        .def(py::init<>())
        .def_readwrite("name", &PointerAssembly::name)
        .def_readwrite("body", &PointerAssembly::body)
        .def_readwrite("kind", &PointerAssembly::kind)
        .def_readwrite("axial_position", &PointerAssembly::axial_position)
        .def_readwrite("shaft_lower", &PointerAssembly::shaft_lower)
        .def_readwrite("shaft_upper", &PointerAssembly::shaft_upper)
        .def_readwrite("front", &PointerAssembly::front);

    py::class_<Antikythera, GearTrain>(module, "Antikythera")
        .def(py::init<>())
        .def_readwrite("dials", &Antikythera::dials)
        .def_readwrite("pointers", &Antikythera::pointers);

    py::enum_<LunarPhase>(module, "LunarPhase")
        .value("New", LunarPhase::New)
        .value("WaxingCrescent", LunarPhase::WaxingCrescent)
        .value("FirstQuarter", LunarPhase::FirstQuarter)
        .value("WaxingGibbous", LunarPhase::WaxingGibbous)
        .value("Full", LunarPhase::Full)
        .value("WaningGibbous", LunarPhase::WaningGibbous)
        .value("LastQuarter", LunarPhase::LastQuarter)
        .value("WaningCrescent", LunarPhase::WaningCrescent);

    py::class_<AstronomicalReading>(module, "AstronomicalReading")
        .def_readonly("calendar_days", &AstronomicalReading::calendar_days)
        .def_readonly("solar_longitude", &AstronomicalReading::solar_longitude)
        .def_readonly("lunar_longitude", &AstronomicalReading::lunar_longitude)
        .def_readonly("phase_turn", &AstronomicalReading::phase_turn)
        .def_readonly("illuminated_fraction", &AstronomicalReading::illuminated_fraction)
        .def_readonly("phase", &AstronomicalReading::phase)
        .def_readonly("egyptian_month", &AstronomicalReading::egyptian_month)
        .def_readonly("egyptian_day", &AstronomicalReading::egyptian_day)
        .def_readonly("solar_sign", &AstronomicalReading::solar_sign)
        .def_readonly("lunar_sign", &AstronomicalReading::lunar_sign)
        .def_readonly("metonic_cell", &AstronomicalReading::metonic_cell)
        .def_readonly("metonic_year", &AstronomicalReading::metonic_year)
        .def_readonly("metonic_month", &AstronomicalReading::metonic_month)
        .def_readonly("saros_cell", &AstronomicalReading::saros_cell)
        .def_readonly("games_year", &AstronomicalReading::games_year)
        .def_readonly("callippic_quarter", &AstronomicalReading::callippic_quarter)
        .def_readonly("exeligmos_hours", &AstronomicalReading::exeligmos_hours)
        .def_readonly("solar_eclipse_cell", &AstronomicalReading::solar_eclipse_cell)
        .def_readonly("lunar_eclipse_cell", &AstronomicalReading::lunar_eclipse_cell)
        .def_readonly("lunar_speed_departure", &AstronomicalReading::lunar_speed_departure);
    module.def("read_astronomy", &read_astronomy);
    module.def("dial_turns", &dial_turns);
    module.def("lunar_phase_name", &lunar_phase_name);
}
