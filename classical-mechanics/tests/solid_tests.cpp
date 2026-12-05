#include <cmath>
#include <functional>
#include <iostream>
#include <numbers>

#include <mechanics/gears/assembly.hpp>
#include <mechanics/gears/gears.hpp>
#include <mechanics/numerics/certification/solid_sweep.hpp>
#include <mechanics/physics/constraints/nonpenetration.hpp>
#include <mechanics/physics/evolution/flow.hpp>

#ifdef MECHANICS_ANTIKYTHERA
#include <antikythera/antikythera.hpp>
#endif

using namespace mechanics;


namespace {

RigidBody fixture_frame() {
    return {"frame", definitions::ContinuousMatter{*math::solid_box({1, 1, 1}), 1}};
}


void check(bool condition, const char *message) {
    if (!condition)
        throw std::runtime_error(message);
}


template <class F> void blocked(F f) {
    bool rejected = false;
    try {
        f();
    } catch (const SolidIntersection &) {
        rejected = true;
    }
    check(rejected, "solid penetration was accepted");
}


Solid solid(std::string name, math::RegionShape shape, Vec3 centre = {}) {
    Solid result{std::move(name), std::move(shape)};
    result.set_centre(centre);

    return result;
}


}


int main() {
    int failures = 0;
    auto test = [&](const char *name, std::function<void()> f) {
        try {
            f();
            std::cout << "PASS " << name << '\n';
        } catch (const std::exception &e) {
            ++failures;
            std::cerr << "FAIL " << name << ": " << e.what() << '\n';
        }
    };
    test("self-intersecting outlines cannot masquerade as convex prisms", [] {
        math::ConvexPrism star;
        star.lower = -.01;
        star.upper = .01;

        for (int index : {0, 2, 4, 1, 3}) {
            double a = 2 * std::numbers::pi * index / 5;
            star.polygon.push_back({std::cos(a), std::sin(a), 0});
        }
        bool rejected = false;
        try {
            math::Region shape({star});
        } catch (const std::invalid_argument &) {
            rejected = true;
        }
        check(rejected, "self-intersecting material boundary was accepted");
    });

    test("shared rotor indices do not exempt different tilted pivots", [] {
        PhysicalModel model{fixture_frame()};
        for (auto body : std::vector<RigidBody>{{"rotor", 1, {1, 1, 1}}, {"carrier", 1, {1, 1, 1}}})
            model.add_body(std::move(body));
        for (BodyId id = 1; id < model.bodies().size(); ++id)
            model.add_hinge({id, model.frame(), {}, {0, 0, 1}});
        auto a = solid("first", math::solid_box({.02, .02, .02})), b = a;
        b.set_name("second");
        a.set_rotor(1);
        b.set_rotor(1);
        a.set_carrier(2);
        b.set_carrier(2);
        a.set_frame(Quaternion::axis_angle({1, 0, 0}, std::numbers::pi / 2));
        b.set_frame(Quaternion::axis_angle({1, 0, 0}, std::numbers::pi / 2));
        b.set_orbit_offset({0, 0, .005});
        model.set_solids({a, b});
        PhysicalState state;
        state = PhysicalState{[] {
            std::vector<BodyState> bodies(3, HingedBodyState{});
            bodies[0] = RestingBodyState{};
            return bodies;
        }()};
        blocked([&] {
            evolve(model, state, 0);
        });
    });

    test("overlapping dynamic volumes rejected at zero time", [] {
        PhysicalModel model{fixture_frame()};
        for (auto body : std::vector<RigidBody>{{"moving", 1, {1, 1, 1}}})
            model.add_body(std::move(body));
        auto a = solid("moving box", math::solid_box({1, 1, 1}));
        a.set_rigid_body(1);
        model.set_solids({a, solid("wall", math::solid_box({1, 1, 1}), {.5, 0, 0})});
        PhysicalState state;
        state = PhysicalState{[] {
            std::vector<BodyState> bodies(2, FreeBodyState{});
            bodies[0] = RestingBodyState{};
            return bodies;
        }()};
        blocked([&] {
            evolve(model, state, 0);
        });
        blocked([&] {
            evolve(model, state, 0);
        });
    });

    test("closed bore contains empty space, not a filled disc", [] {
        auto shaft = solid("shaft", math::solid_ring(0, .00065, .01));
        shaft.set_rotor(1);
        auto plate =
            solid("bored plate", solid_perforated_plate(.1, .1, .002, {{{0, 0, 0}, .0008}}));
        PhysicalState state;
        state = PhysicalState{[] {
            std::vector<BodyState> bodies(2, HingedBodyState{});
            bodies[0] = RestingBodyState{};
            return bodies;
        }()};
        check(solid_pair_separated(shaft, plate, state), "shaft did not fit its physical bore");
        plate.set_shape(math::solid_box({.1, .1, .002}));
        check(!solid_pair_separated(shaft, plate, state), "filled cover did not block shaft");
    });

    test("mixed tilted and axial solids retain their full thickness", [] {
        PhysicalModel model{fixture_frame()};
        for (auto body : std::vector<RigidBody>{{"tilted", 1, {1, 1, 1}}})
            model.add_body(std::move(body));
        auto moving = solid("tilted box", math::solid_box({.1, .1, .1}));
        moving.set_rigid_body(1);
        model.set_solids({solid("fixed box", math::solid_box({1, 1, 1})), moving});
        PhysicalState state;
        state = PhysicalState{
            {RestingBodyState{},
             FreeBodyState{
                 {0, 0, .45}, Quaternion::axis_angle({1, 0, 0}, std::numbers::pi / 4), {}, {}}},
            state.time()};
        blocked([&] {
            evolve(model, state, 0);
        });
    });

    test("translation cannot tunnel through a thin obstacle", [] {
        PhysicalModel model{fixture_frame()};
        for (auto body : std::vector<RigidBody>{{"moving", 1, {1, 1, 1}}})
            model.add_body(std::move(body));
        auto a = solid("moving box", math::solid_box({.01, .01, .01}));
        a.set_rigid_body(1);
        model.set_solids({a, solid("thin wall", math::solid_box({.001, .1, .1}))});
        PhysicalState from;
        from = PhysicalState{{RestingBodyState{}, FreeBodyState{{-.1, 0, 0}, {}, {20, 0, 0}, {}}},
                             from.time()};
        auto to = from;
        to.free(1).set_position({.1, 0, 0});
        evolve(model, from, 0);
        evolve(model, to, 0);
        blocked([&] {
            numerics::certification::verify_solid_sweep(model, from, to);
        });
        EvolutionOptions options;
        options.max_step = .01;
        blocked([&] {
            evolve(model, from, .01, {}, VelocityVerlet{}, options);
        });
        blocked([&] {
            evolve(model, from, .01, {}, SymplecticEuler{}, options);
        });
        check(from.free(1).position().x == -.1, "rejected step modified input");
    });

    test("unwrapped complete revolution cannot skip a collision", [] {
        PhysicalModel model{fixture_frame()};
        for (auto body : std::vector<RigidBody>{{"rotor", 1, {1, 1, 1}}})
            model.add_body(std::move(body));
        for (BodyId id = 1; id < model.bodies().size(); ++id)
            model.add_hinge({id, model.frame(), {}, {0, 0, 1}});
        auto arm = solid("eccentric arm", math::solid_box({.02, .1, .02}), {.1, 0, 0});
        // Geometry offset rotates; the pivot remains at the origin.
        auto p = arm.shape()->pieces();

        for (auto &v : p[0].polygon)
            v.x += .1;
        arm.set_shape(std::make_shared<math::Region>(p));
        arm.set_centre({});
        arm.set_rotor(1);
        model.set_solids({arm, solid("obstacle", math::solid_box({.03, .03, .03}), {0, .1, 0})});
        PhysicalState from;
        from = PhysicalState{{RestingBodyState{}, HingedBodyState{0, 2 * std::numbers::pi}},
                             from.time()};
        auto to = from;
        to.hinged(1).set_angle(2 * std::numbers::pi);
        evolve(model, from, 0);
        evolve(model, to, 0);
        blocked([&] {
            numerics::certification::verify_solid_sweep(model, from, to);
        });
        EvolutionOptions options;
        options.max_step = 1;
        blocked([&] {
            evolve(model, from, 1, {}, VelocityVerlet{}, options);
        });
    });

    test("changing body orientation cannot tunnel through solids", [] {
        PhysicalModel model{fixture_frame()};
        for (auto body : std::vector<RigidBody>{{"rod", 1, {1, 1, 1}}})
            model.add_body(std::move(body));
        auto rod = solid("rod", math::solid_box({.2, .01, .01}));
        rod.set_rigid_body(1);
        model.set_solids({rod, solid("obstacle", math::solid_box({.01, .01, .01}), {0, .08, 0})});
        PhysicalState state;
        state = PhysicalState{
            {RestingBodyState{}, FreeBodyState{{}, {}, {}, {0, 0, 2 * std::numbers::pi}}},
            state.time()};
        evolve(model, state, 0);
        EvolutionOptions options;
        options.max_step = 1;
        blocked([&] {
            evolve(model, state, 1, {}, VelocityVerlet{}, options);
        });
    });

    test("free translating solid retains analytic dynamics", [] {
        PhysicalModel model{fixture_frame()};
        for (auto body : std::vector<RigidBody>{{"box", 2, {1, 1, 1}}})
            model.add_body(std::move(body));
        auto a = solid("box", math::solid_box({.01, .01, .01}));
        a.set_rigid_body(1);
        model.set_solids({a, solid("remote wall", math::solid_box({.01, .1, .1}), {1, 0, 0})});
        PhysicalState state;
        state =
            PhysicalState{{RestingBodyState{}, FreeBodyState{{}, {}, {1, 0, 0}, {}}}, state.time()};
        auto r = evolve(model, state, .1).state;
        check(std::abs(r.free(1).position().x - .05) < 1e-14,
              "collision verification altered free flight");
    });

    test("two moving solids are checked at the same physical instant", [] {
        PhysicalModel model{fixture_frame()};
        for (auto body : std::vector<RigidBody>{{"a", 1, {1, 1, 1}}, {"b", 1, {1, 1, 1}}})
            model.add_body(std::move(body));
        auto a = solid("a", math::solid_box({.01, .01, .01})),
             b = solid("b", math::solid_box({.01, .01, .01}));
        a.set_rigid_body(1);
        b.set_rigid_body(2);
        model.set_solids({a, b});
        PhysicalState state;
        state =
            PhysicalState{{RestingBodyState{}, FreeBodyState{{-.1, -.1, 0}, {}, {20, 20, 0}, {}},
                           FreeBodyState{{-.1, .1, 0}, {}, {20, -20, 0}, {}}},
                          state.time()};
        EvolutionOptions options;
        options.max_step = .01;
        blocked([&] {
            evolve(model, state, .01, {}, VelocityVerlet{}, options);
        });
        state = PhysicalState{{RestingBodyState{}, FreeBodyState{{-.1, 0, 0}, {}, {20, 0, 0}, {}},
                               FreeBodyState{{-.08, 0, 0}, {}, {20, 0, 0}, {}}},
                              state.time()};
        auto next = evolve(model, state, .01, {}, VelocityVerlet{}, options).state;
        check(std::abs(next.free(2).position().x - next.free(1).position().x - .02) < 1e-14,
              "parallel free flight was blocked or changed");
    });

    test("cached proof is invalidated by geometry or attachment changes", [] {
        PhysicalModel model{fixture_frame()};
        for (auto body : std::vector<RigidBody>{{"box", 1, {1, 1, 1}}})
            model.add_body(std::move(body));
        auto a = solid("box", math::solid_box({.01, .01, .01}));
        a.set_rigid_body(1);
        model.set_solids({a, solid("wall", math::solid_box({.01, .01, .01}), {.1, 0, 0})});
        PhysicalState state;
        state = PhysicalState{[] {
            std::vector<BodyState> bodies(2, FreeBodyState{});
            bodies[0] = RestingBodyState{};
            return bodies;
        }()};
        evolve(model, state, 0);
        evolve(model, state, 0);
        auto solids = model.solids();
        solids[1].set_centre({});
        model.set_solids(std::move(solids));
        blocked([&] {
            evolve(model, state, 0);
        });
    });

#ifdef MECHANICS_ANTIKYTHERA
    test("reference shafts and pointers have admissible physical volumes", [] {
        Antikythera train;
        evolve(train.model, train.initial_state, 0);
        check(train.model.solids().size() >= 130, "physical assembly incomplete");
        auto shafts = shaft_geometry(train);
        check(shafts[7].radius + shafts[8].radius < .0011, "eccentric shafts intersect");
        const auto solar =
            std::find_if(train.pointers.begin(), train.pointers.end(), [](const auto &pointer) {
                return pointer.kind == PointerKind::solar;
            });
        const auto lunar =
            std::find_if(train.pointers.begin(), train.pointers.end(), [](const auto &pointer) {
                return pointer.kind == PointerKind::lunar;
            });
        check(solar != train.pointers.end() && lunar != train.pointers.end(),
              "physical pointers missing");
        check(solar->axial_position > lunar->axial_position + .008,
              "Sun hand intersects Moon phase ball");
        auto broken = train.model;
        auto solids = broken.solids();
        auto b = std::find_if(solids.begin(), solids.end(), [](const Solid &p) {
            return p.name() == "Moon hand";
        });
        b->set_shape(math::solid_box({.02, .02, .0008}));
        broken.set_solids(std::move(solids));
        blocked([&] {
            evolve(broken, train.initial_state, 0);
        });
    });

    test("fixed arbors cannot orbit when their rotor angle changes", [] {
        Antikythera train;
        auto state = train.initial_state;

        for (std::size_t i = 1; i < state.bodies().size(); ++i)
            state.hinged(i).set_angle(.37 * i);

        for (const auto &[body_id, mount] : train.mounts) {
            auto p = point_position(train.mounts, state, mount.body);

            if ((mount.carrier == train.model.frame()))
                check(math::norm(p - mount.centre) == 0, "fixed shaft changed its centre");
            else
                check(std::abs(math::norm(p - train.mounts.at(mount.carrier).centre) -
                               math::norm(mount.local)) < 1e-14,
                      "carried shaft left its prescribed orbit");
        }
    });

#endif

    return failures ? 1 : 0;
}
