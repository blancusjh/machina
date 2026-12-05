#include <antikythera/antikythera.hpp>

namespace mechanics::examples {

static void attach_pointer_specification(Specification &train) {
    train.pointers = {
        {"sun", 1, PointerKind::solar, .057, .057 - .0004, .057 + .0004, true},
        {"moon", 10, PointerKind::lunar, .047, .0466, .0474, true},
        {"metonic", 13, PointerKind::rear_long, -.047, -.047 - .003, -.047 + .0004, false},
        {"games", 14, PointerKind::rear_short, -.0484, -.0484 - .003, -.0484 + .0004, false},
        {"callippic", 16, PointerKind::rear_short, -.0484, -.0484 - .003, -.0484 + .0004, false},
        {"saros", 18, PointerKind::rear_long, -.047, -.047 - .003, -.047 + .0004, false},
        {"exeligmos", 20, PointerKind::rear_short, -.0484, -.0484 - .003, -.0484 + .0004, false}};
}


#include "antikythera.inc"


static Antikythera assembled_example() {
    auto specification = antikythera_specification();
    specification.include_arbor_solids = true;
    for (const auto &pointer : specification.pointers)
        specification.shaft_attachments.push_back(
            {pointer.body, pointer.shaft_lower, pointer.shaft_upper});
    specification.shaft_attachments.push_back({specification.drive, .0246, .0282});
    auto solids = assembly_solids(specification);
    auto dials = specification.dials;
    auto pointers = specification.pointers;
    Antikythera train{assemble_train(std::move(specification), std::move(solids))};
    train.dials = std::move(dials);
    train.pointers = std::move(pointers);
    return train;
}


Antikythera::Antikythera() : Antikythera{assembled_example()} {}
}
