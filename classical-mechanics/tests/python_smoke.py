import math
import classical_mechanics as cm

particles = [cm.Particle(2, cm.Vec3(-1, 0, 0)), cm.Particle(2, cm.Vec3(1, 0, 0))]
distribution = cm.Matter(particles).mass_distribution()
assert distribution.mass == 4 and distribution.centre_of_mass.x == 0
assert distribution.inertia(1, 1) == 4
box = cm.ContinuousMatter(cm.solid_box(cm.Vec3(1, 2, 3)), 5)
assert box.mass_distribution().mass == 30
assert cm.Force(0, cm.Vec3(0, 4, 0), cm.Vec3(2, 0, 0)).torque_about(cm.Vec3(1, 0, 0)).z == 4

for constructor in (
    lambda: cm.Particle(0, cm.Vec3()),
    lambda: cm.Particle(1, cm.Vec3(float("nan"), 0, 0)),
    lambda: cm.Force(0, cm.Vec3(float("inf"), 0, 0), cm.Vec3()),
    lambda: cm.Torque(0, cm.Vec3(), cm.Vec3(0, float("nan"), 0)),
    lambda: cm.ContinuousMatter(cm.solid_box(cm.Vec3(1, 1, 1)), 0),
    lambda: cm.Matter([]),
):
    try:
        constructor()
    except ValueError:
        pass
    else:
        raise AssertionError("an object outside its domain was constructed")
particle = cm.Particle(2, cm.Vec3(1, 0, 0))
assert particle.momentum(cm.Vec3(0, 3, 0)).y == 6
force = cm.Force(0, cm.Vec3(0, 4, 0), cm.Vec3(2, 0, 0))
assert force.torque_about(cm.Line(cm.Vec3(1, 0, 0), cm.Vec3(0, 0, 1))) == 4
for obj, attribute, value in ((particle, "mass", -1), (force, "vector", cm.Vec3(float("nan"), 0, 0))):
    try:
        setattr(obj, attribute, value)
    except AttributeError:
        pass
    else:
        raise AssertionError("an invariant was bypassed through a writable property")
force_vector = force.vector
force_vector.y = float("nan")
assert force.vector.y == 4

options = cm.EvolutionOptions()
assert options.constraint_displacement_tolerance == 1e-10
assert options.constraint_velocity_tolerance == 1e-10
assert options.angular_stop_gap_tolerance == 1e-10
assert not hasattr(options, "constraint_tolerance")

train = cm.demonstration_train(material_density=8700)
initial = train.initial_state
result = cm.evolve(train.model, initial, 1.0)
assert initial.time == 0
assert result.state.time == 1
angles = [b.angle for b in result.state.bodies[1:]]
assert abs(angles[0] - 2) < 1e-12
assert abs(angles[1] + 1) < 1e-12
assert abs(angles[2] - 1 / 3) < 1e-12
assert abs(cm.total_energy(train.model, result.state) - cm.total_energy(train.model, initial)) < 1e-14
assert not any(name in dir(cm) for name in ("Filament", "Renderer", "Eigen"))

# User-defined physical objects and state, independent of the supplied demo.
body = cm.RigidBody("oscillator", 1, cm.Vec3(1, 1, 1))
spring = cm.TorsionalSpring(1, 0, 4.0, 0)
model = cm.PhysicalModel(cm.RigidBody("frame", cm.Matter(cm.ContinuousMatter(cm.solid_box(cm.Vec3(1, 1, 1)), 1))))
model.add_body(body)
model.add_hinge(cm.Hinge(1, model.frame(), cm.Vec3(), cm.Vec3(0, 0, 1)))
model.springs = [spring]
rotor = cm.HingedBodyState()
rotor.angle = 1
state = cm.PhysicalState([cm.RestingBodyState(), rotor])
state = cm.evolve(model, state, 1).state
assert abs(state.hinged(1).angle - math.cos(2)) < 1e-5
try:
    cm.evolve(model, state, -1)
except ValueError:
    pass
else:
    raise AssertionError("negative interval accepted")
state = cm.evolve(model, state, .1, cm.ForceSystem(), cm.SymplecticEuler()).state
assert state.time == 1.1
print("Python object definitions, evolution, physics observations, integrator selection and failure contracts passed")

if hasattr(cm, "Antikythera"):
    antik = cm.Antikythera()
    assert len(antik.gears) == 35 and len(antik.model.bodies) == 22
    assert len(antik.model.pin_and_slots) == 1
    loads = cm.ForceSystem()
    loads = cm.ForceSystem([], [cm.Torque(antik.drive, cm.Vec3(0, 0, -1e-5), cm.Vec3())])
    result = cm.evolve(antik.model, antik.initial_state, 1, loads)
    assert result.state.hinged(1).angle > 0
    assert result.diagnostics.constraint_residual < 1e-10
    assert antik.initial_state.hinged(1).angle == 0
    assert {d.name for d in antik.dials} == {'sun', 'moon', 'carrier', 'metonic', 'games', 'callippic', 'saros', 'exeligmos'}
    print('Complete Antikythera object, nonlinear interaction and torque-driven evolution passed')

    reading = cm.read_astronomy(antik, result.state)
    assert 0 <= reading.illuminated_fraction <= 1
    assert 0 <= reading.solar_longitude < 360
    assert 0 <= reading.lunar_longitude < 360
    assert abs(reading.calendar_days - cm.dial_turns(antik, result.state, "sun") * 365.2422) < 1e-12
    assert cm.lunar_phase_name(reading.phase)
    print('Astronomical observations and lunar phase exposed through Python passed')

# A user-built spatial body cannot cross an obstacle between valid endpoints.
spatial = cm.RigidBody("moving box", 1, cm.Vec3(1, 1, 1))
moving = cm.Solid("moving box", cm.solid_box(cm.Vec3(.01, .01, .01)))
moving.rigid_body = 1
wall = cm.Solid("thin wall", cm.solid_box(cm.Vec3(.001, .1, .1)))
collision_model = cm.PhysicalModel(cm.RigidBody("frame", cm.Matter(cm.ContinuousMatter(cm.solid_box(cm.Vec3(1, 1, 1)), 1))))
collision_model.add_body(spatial)
collision_model.solids = [moving, wall]
body_state = cm.FreeBodyState()
body_state.position, body_state.momentum = cm.Vec3(-.1, 0, 0), cm.Vec3(20, 0, 0)
collision_state = cm.PhysicalState([cm.RestingBodyState(), body_state])
try:
    cm.evolve(collision_model, collision_state, .01)
except cm.SolidIntersection:
    pass
else:
    raise AssertionError("spatial body tunneled through a thin wall")
assert collision_state.time == 0 and collision_state.free(1).position.x == -.1
if hasattr(cm, "Antikythera"):
    assert len(antik.model.solids) == 172
print('Python physical shapes, nonpenetration and atomic failure passed')
